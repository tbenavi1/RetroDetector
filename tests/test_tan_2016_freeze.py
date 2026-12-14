"""The freeze of the test on Tan et al. 2016, after the test: what was signed is kept,
the freeze held at the commit of the run, and the checker still refuses what it refused.

**The freeze has done its work.** Run 019 was made once from the commit S below and its
report is merged (run report 019). Until then a test here held the files of the freeze
to their manifest in the working tree. Development goes on now, so the working tree is
no longer held to S: a later change of the package or of a script is no breach.

What stays:

- **The signed record and the manifest are kept as they were signed,** byte for byte.
  They say what was frozen, and they are not written again.
- **A historical check.** In a checkout of S, with the history that reaches it,
  ``freeze_files.py --signed`` still passes: the record names R and the 31 files are
  those of the manifest. A clone without that history skips it.
- **The checker's refusals, on fixtures:** a repository of its own with copies of the
  bound files, signed rightly and wrongly.

The files of the run itself are held by ``tests/test_run_report_019.py``.
"""

import hashlib
import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

from conftest import needs_commit

REPO = Path(__file__).resolve().parents[1]
FOLDER = REPO / "docs/dev/truth-sets/tan-2016"
SCRIPT = FOLDER / "freeze_files.py"
# R, the commit of dev that was reviewed (the merge of pull request 69), and S, the
# commit of the run (the merge of pull request 70, which signed the record)
REVIEWED = "f4b58f25437ba21c6d4700536dd184456fcca8b5"
RUN_COMMIT = "467e0c30d86348699a39f6e1f24b6660c0370e37"
TREE_OF_THE_RUN = "7766b5b1b342d21c5478ef791229031086d41bc2"
# the two files that the signing wrote, as they are at S
SIGNED = {
    "freeze-record.md": "e9d40f45faab5a1b0dcf6308314c94f357602ccce72a17ffe4b8fca8fc288630",
    "freeze-files.sha256": "6eaf691e63538b0db73c86d460225c4e7855e05532f33086f606097b34221276",
}


def module():
    spec = importlib.util.spec_from_file_location("freeze_files", SCRIPT)
    found = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(found)
    return found


def test_the_signed_record_and_the_manifest_are_kept():
    for name, digest in SIGNED.items():
        assert hashlib.sha256((FOLDER / name).read_bytes()).hexdigest() == digest, name
    record = (FOLDER / "freeze-record.md").read_text()
    (status,) = module().status_lines(record)
    assert status == f"**Status: frozen on 13 December 2026, with the code of commit {REVIEWED}.**"
    # the manifest names the record by the digest that it has, and 31 files
    manifest = (FOLDER / "freeze-files.sha256").read_text().splitlines()
    assert len(manifest) == 31
    assert (
        f"{SIGNED['freeze-record.md']}  docs/dev/truth-sets/tan-2016/freeze-record.md" in manifest
    )
    for name in (
        "pyproject.toml",
        "src/retrodetector/genome_evidence.py",
        "src/retrodetector/junction_evidence.py",
        "docs/dev/benchmarks/aligned_at_junction.py",
        "docs/dev/benchmarks/between_genes.py",
        "docs/dev/truth-sets/tan-2016/assay_events.tsv",
        "docs/dev/truth-sets/tan-2016/scoring-rule.md",
        "docs/dev/truth-sets/tan-2016/score.py",
        "docs/dev/truth-sets/tan-2016/freeze_files.py",
        "docs/dev/run-reports/001/provenance/inputs/downloads.sha256",
        "docs/dev/run-reports/008/preflight.lines.tsv",
        "docs/dev/run-reports/008/preflight.runs.tsv",
        "docs/dev/run-reports/008/left-on-cluster.tsv",
        "docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md",
        "docs/dev/run-specs/019/reads_in.py",
        "docs/dev/run-specs/019/rehearsal_reads.py",
        "docs/dev/run-specs/019/rehearsal_check.py",
    ):
        assert any(line.endswith("  " + name) for line in manifest), name
    assert not any(line.endswith("freeze-files.sha256") for line in manifest)


def test_the_freeze_held_at_the_commit_of_the_run(tmp_path):
    """Historical: in a checkout of S, the signed check passes as the first job of run
    019 ran it. The working tree of today is not asked."""
    needs_commit(RUN_COMMIT)
    needs_commit(REVIEWED)

    def git(*arguments: str) -> subprocess.CompletedProcess:
        return subprocess.run(["git", "-C", str(REPO), *arguments], capture_output=True, text=True)

    assert git("rev-parse", f"{RUN_COMMIT}^{{tree}}").stdout.strip() == TREE_OF_THE_RUN
    assert git("merge-base", "--is-ancestor", REVIEWED, RUN_COMMIT).returncode == 0
    assert git("merge-base", "--is-ancestor", RUN_COMMIT, "HEAD").returncode == 0
    checkout = tmp_path / "at-the-run"
    added = git("worktree", "add", "--detach", str(checkout), RUN_COMMIT)
    assert added.returncode == 0, added.stderr
    try:
        script = checkout / "docs/dev/truth-sets/tan-2016/freeze_files.py"
        done = subprocess.run(
            [sys.executable, str(script), "--signed"], capture_output=True, text=True
        )
        assert done.returncode == 0, done.stderr
        assert f"with the code of commit {REVIEWED}." in done.stderr
        assert "the bound files are those of the reviewed commit" in done.stderr
        assert "31 files, as in the manifest" in done.stderr
        # the two files of the signing there are the two that are kept here
        for name, digest in SIGNED.items():
            there = checkout / "docs/dev/truth-sets/tan-2016" / name
            assert hashlib.sha256(there.read_bytes()).hexdigest() == digest, name
    finally:
        git("worktree", "remove", "--force", str(checkout))


def test_a_changed_file_a_missing_file_and_a_stray_file_are_found(tmp_path, monkeypatch):
    found = module()
    manifest = tmp_path / "freeze-files.sha256"
    monkeypatch.setattr(found, "MANIFEST", manifest)
    assert found.problems() == ["freeze-files.sha256 is missing"]
    names = found.bound()
    lines = [f"{found.digest(name)}  {name}\n" for name in names]
    manifest.write_text("".join(lines))
    assert found.problems() == []
    manifest.write_text("".join(lines[1:]))
    assert found.problems() == [f"{names[0]}: belongs to the freeze and is not in the manifest"]
    manifest.write_text("".join(lines) + f"{'0' * 64}  README.md\n")
    assert found.problems() == ["README.md: is in the manifest and does not belong to the freeze"]
    manifest.write_text(f"{'0' * 64}  {names[0]}\n" + "".join(lines[1:]))
    (wrong,) = found.problems()
    assert wrong.startswith(f"{names[0]}: has the SHA-256") and wrong.endswith("0" * 64)
    manifest.write_text("".join(lines) + lines[0])
    assert "a file twice" in found.problems()[0]


def run_git(folder: Path, *arguments: str) -> str:
    done = subprocess.run(
        ["git", "-C", str(folder), "-c", "user.name=test", "-c", "user.email=test@example.org"]
        + ["-c", "commit.gpgsign=false", *arguments],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr
    return done.stdout.strip()


def copy_of_the_bound_files(folder: Path) -> tuple[Path, str]:
    """A repository of its own with the bound files and the manifest as they are here,
    committed once: the commit that is reviewed."""
    found = module()
    for name in [*found.bound(), found.MANIFEST_NAME]:
        (folder / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(REPO / name, folder / name)
    # a draft, whatever the record of this checkout says
    record = folder / "docs/dev/truth-sets/tan-2016/freeze-record.md"
    lines = record.read_text().splitlines()
    (number,) = [index for index, line in enumerate(lines) if line.startswith("**Status: ")]
    lines[number] = "**Status: draft, written for a test. Not frozen.**"
    record.write_text("\n".join(lines) + "\n")
    run_git(folder, "init", "-q")
    write_manifest(folder)
    run_git(folder, "add", "-A")
    run_git(folder, "commit", "-q", "-m", "reviewed")
    return record, run_git(folder, "rev-parse", "HEAD")


def its_script(folder: Path, action: str) -> subprocess.CompletedProcess:
    script = folder / "docs/dev/truth-sets/tan-2016/freeze_files.py"
    return subprocess.run([sys.executable, str(script), action], capture_output=True, text=True)


def write_manifest(folder: Path) -> None:
    assert its_script(folder, "--write").returncode == 0


def sign(record: Path, commit: str, date: str = "14 December 2026") -> None:
    lines = record.read_text().splitlines()
    (number,) = [index for index, line in enumerate(lines) if line.startswith("**Status: ")]
    lines[number] = f"**Status: frozen on {date}, with the code of commit {commit}.**"
    record.write_text("\n".join(lines) + "\n")


def test_a_signed_record_names_the_commit_that_was_reviewed(tmp_path):
    """The signing, in a repository of its own: the status line and the line of the
    record in the manifest change, and nothing else."""
    record, reviewed = copy_of_the_bound_files(tmp_path)
    done = its_script(tmp_path, "--signed")
    assert done.returncode != 0 and "not signed" in done.stderr
    sign(record, reviewed)
    write_manifest(tmp_path)
    # signed in the working copy, and then as the commit of the run
    done = its_script(tmp_path, "--signed")
    assert done.returncode == 0, done.stderr
    assert f"with the code of commit {reviewed}." in done.stderr
    assert "the bound files are those of the reviewed commit" in done.stderr
    run_git(tmp_path, "commit", "-q", "-a", "-m", "signed")
    assert its_script(tmp_path, "--signed").returncode == 0
    changed = run_git(tmp_path, "diff", "--name-only", reviewed, "HEAD").splitlines()
    assert sorted(changed) == [
        "docs/dev/truth-sets/tan-2016/freeze-files.sha256",
        "docs/dev/truth-sets/tan-2016/freeze-record.md",
    ]


def test_a_signing_for_another_commit_or_of_other_files_is_refused(tmp_path):
    record, reviewed = copy_of_the_bound_files(tmp_path)
    scorer = tmp_path / "docs/dev/truth-sets/tan-2016/score.py"

    def refused(words: str) -> bool:
        done = its_script(tmp_path, "--signed")
        return done.returncode != 0 and words in done.stderr

    def back() -> None:
        run_git(tmp_path, "checkout", "-q", reviewed, "--", ".")

    # a commit that is no commit of the repository, and a line that names none
    sign(record, "0" * 40)
    write_manifest(tmp_path)
    assert refused(f"{'0' * 40} is no commit of this repository")
    sign(record, reviewed[:12])
    assert refused("not signed")
    sign(record, reviewed, date="tomorrow")
    assert refused("not signed")
    # two status lines
    sign(record, reviewed)
    record.write_text(record.read_text() + "\n**Status: draft, as well.**\n")
    assert refused("exactly one status line")
    back()
    # a scorer that was changed after the review, with the manifest written again: the
    # files agree with the manifest, and are not the files that were reviewed
    sign(record, reviewed)
    scorer.write_text(scorer.read_text() + "# a change after the review\n")
    write_manifest(tmp_path)
    assert its_script(tmp_path, "--check").returncode == 0
    assert refused("score.py: is not the file of the reviewed commit")
    back()
    # the record changed in more than its status line
    sign(record, reviewed)
    record.write_text(record.read_text().replace("at least ten distinct", "at least two distinct"))
    write_manifest(tmp_path)
    assert refused("differs from the draft of")
    back()
    # a file that was added to a bound folder, and a line of the manifest that changed
    sign(record, reviewed)
    (tmp_path / "src/retrodetector/later.py").write_text("\n")
    write_manifest(tmp_path)
    assert refused("later.py: bound now, and not a file of")
    (tmp_path / "src/retrodetector/later.py").unlink()
    back()
    # a commit that is in the repository and is no ancestor of the checkout
    sign(record, reviewed)
    write_manifest(tmp_path)
    run_git(tmp_path, "commit", "-q", "-a", "-m", "signed")
    signed = run_git(tmp_path, "rev-parse", "HEAD")
    run_git(tmp_path, "checkout", "-q", "--detach", reviewed)
    sign(record, signed)
    write_manifest(tmp_path)
    assert refused("is no ancestor of the checkout")
    # and a signing whose manifest was not written again for the record
    back()
    sign(record, reviewed)
    assert refused("freeze-record.md: has the SHA-256")
