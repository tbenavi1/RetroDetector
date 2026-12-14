"""The files that the freeze record of the test on Tan et al. 2016 binds are those of its
manifest.

**This test is the freeze in the repository.** A change of the package, of the two
scripts beside it, of the truth-set folder, or of the specification of the scored run
fails here until the manifest is written again, and that is to be seen in the pull
request. After the freeze record is signed the manifest is not written again before the
scored run is reported. When that report is merged, the freeze has done its work and
this test goes, in a pull request that says so.
"""

import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
FOLDER = REPO / "docs/dev/truth-sets/tan-2016"
SCRIPT = FOLDER / "freeze_files.py"


def module():
    spec = importlib.util.spec_from_file_location("freeze_files", SCRIPT)
    found = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(found)
    return found


def test_the_files_of_the_freeze_are_those_of_the_manifest():
    done = subprocess.run([sys.executable, str(SCRIPT), "--check"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert "as in the manifest" in done.stderr


def test_the_freeze_binds_the_package_the_rule_and_the_run():
    bound = module().bound()
    assert len(bound) == len(set(bound))
    package = sorted(
        path.relative_to(REPO).as_posix() for path in (REPO / "src/retrodetector").glob("*.py")
    )
    assert package and set(package) <= set(bound)
    for name in (
        "pyproject.toml",
        "docs/dev/benchmarks/aligned_at_junction.py",
        "docs/dev/benchmarks/between_genes.py",
        "docs/dev/truth-sets/tan-2016/assay_events.tsv",
        "docs/dev/truth-sets/tan-2016/scoring-rule.md",
        "docs/dev/truth-sets/tan-2016/score.py",
        "docs/dev/truth-sets/tan-2016/freeze-record.md",
        "docs/dev/truth-sets/tan-2016/freeze_files.py",
        "docs/dev/run-reports/008/preflight.lines.tsv",
        "docs/dev/run-reports/008/preflight.runs.tsv",
        "docs/dev/run-reports/008/left-on-cluster.tsv",
        "docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md",
        "docs/dev/run-specs/019/reads_in.py",
        "docs/dev/run-specs/019/rehearsal_reads.py",
        "docs/dev/run-specs/019/rehearsal_check.py",
        # the checksums of the two files of ISO1 that the rehearsal reads
        "docs/dev/run-reports/001/provenance/inputs/downloads.sha256",
    ):
        assert name in bound, name
    # the manifest does not bind itself, and nothing that is not tracked
    assert "docs/dev/truth-sets/tan-2016/freeze-files.sha256" not in bound
    tracked = subprocess.run(
        ["git", "-C", str(REPO), "ls-files", "--error-unmatch", *bound],
        capture_output=True,
        text=True,
    )
    assert tracked.returncode == 0, tracked.stderr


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


def test_the_record_is_a_draft_until_it_is_signed():
    """The first job of the scored run asks for the signing, and ends without it."""
    found = module()
    record = (FOLDER / "freeze-record.md").read_text()
    (status,) = found.status_lines(record)
    signed = found.SIGNED.fullmatch(status)
    assert signed or status.startswith("**Status: draft")
    done = subprocess.run([sys.executable, str(SCRIPT), "--signed"], capture_output=True, text=True)
    if not signed:
        assert done.returncode != 0 and "not signed" in done.stderr
        return
    # A signed record: the bound files are those of the reviewed commit, when the
    # history that this checkout has reaches that commit
    reviewed = signed.group(2)
    known = subprocess.run(["git", "-C", str(REPO), "cat-file", "-e", f"{reviewed}^{{commit}}"])
    if known.returncode == 0:
        assert done.returncode == 0, done.stderr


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
