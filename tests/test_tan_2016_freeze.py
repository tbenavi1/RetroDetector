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
import re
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
        "docs/dev/run-specs/019/shared_at_candidates.py",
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
    """The first job of the scored run looks for the signing line, and ends without it."""
    record = (FOLDER / "freeze-record.md").read_text()
    signed = [line for line in record.splitlines() if line.startswith("**Status: frozen on ")]
    drafts = [line for line in record.splitlines() if line.startswith("**Status: draft")]
    assert len(signed) + len(drafts) == 1
    if signed:
        # a signed record names the commit of the code
        assert re.search(r"\b[0-9a-f]{40}\b", signed[0]), signed[0]
