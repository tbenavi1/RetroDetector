"""Tests for run directories: complete or absent, and never written twice."""

from __future__ import annotations

import multiprocessing
import os
import signal
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pytest

import retrodetector.outputs as outputs_module
from retrodetector.outputs import OutputError, OutputSet, staged_directory, tsv_text

SUFFIXES = {"table": "table.tsv", "summary": "summary.json"}


def listing(directory: Path) -> list[str]:
    return sorted(path.name for path in directory.iterdir())


def write_set(outdir: Path, prefix: str = "run", text: str = "new") -> None:
    with OutputSet(outdir, prefix, SUFFIXES) as handles:
        for key, handle in handles.items():
            handle.write(f"{text} {key}\n")


def test_a_run_directory_appears_complete(tmp_path):
    outdir = tmp_path / "deep/out"
    with OutputSet(outdir, "run", SUFFIXES) as handles:
        handles["table"].write("a\n")
        handles["summary"].write("{}\n")
        # nothing is visible under the final name while the run works
        assert listing(outdir) != ["run"] and not (outdir / "run").exists()
        (staging,) = outdir.iterdir()
        assert staging.name.startswith(".run.tmp-")
    assert listing(outdir) == ["run"]
    assert listing(outdir / "run") == ["run.summary.json", "run.table.tsv"]
    assert (outdir / "run/run.table.tsv").read_text() == "a\n"


def test_an_existing_run_directory_is_refused_and_untouched(tmp_path):
    write_set(tmp_path, text="old")
    before = {path.name: path.read_text() for path in (tmp_path / "run").iterdir()}
    with pytest.raises(OutputError, match="already exists and is not an empty directory"):
        OutputSet(tmp_path, "run", SUFFIXES)  # refused before any work
    with pytest.raises(OutputError, match="Choose another prefix or output directory"):
        write_set(tmp_path)
    assert listing(tmp_path) == ["run"]
    assert {path.name: path.read_text() for path in (tmp_path / "run").iterdir()} == before
    # one unrelated file is enough: the directory is not this run's to fill
    (tmp_path / "notes").mkdir()
    (tmp_path / "notes/readme.txt").write_text("mine")
    with pytest.raises(OutputError, match="already exists"):
        write_set(tmp_path, prefix="notes")
    assert listing(tmp_path / "notes") == ["readme.txt"]
    # a file or a link with the name of the run directory is refused too
    (tmp_path / "file").write_text("mine")
    (tmp_path / "link").symlink_to(tmp_path / "nowhere")
    for prefix in ("file", "link"):
        with pytest.raises(OutputError, match="already exists"):
            write_set(tmp_path, prefix=prefix)
    assert (tmp_path / "file").read_text() == "mine" and (tmp_path / "link").is_symlink()
    # an empty directory may be filled, and another prefix is another directory
    (tmp_path / "empty").mkdir()
    write_set(tmp_path, prefix="empty")
    write_set(tmp_path, prefix="second")
    assert listing(tmp_path / "empty") == ["empty.summary.json", "empty.table.tsv"]
    assert listing(tmp_path / "second") == ["second.summary.json", "second.table.tsv"]


@pytest.mark.parametrize("error", [ValueError("bad input"), KeyboardInterrupt(), SystemExit(143)])
def test_a_failed_or_interrupted_run_leaves_nothing(tmp_path, error):
    with pytest.raises(type(error)):
        with OutputSet(tmp_path, "run", SUFFIXES) as handles:
            handles["table"].write("partial\n")
            raise error
    assert listing(tmp_path) == []


def test_a_failure_while_publishing_leaves_nothing(tmp_path, monkeypatch):
    def failing_rename(source, target):
        raise OSError("disk full")

    monkeypatch.setattr(outputs_module.os, "rename", failing_rename)
    with pytest.raises(OutputError, match="could not move the finished outputs.*disk full"):
        write_set(tmp_path)
    assert listing(tmp_path) == []


@pytest.mark.parametrize("failing", ["table", "summary"])
def test_a_file_that_cannot_be_closed_is_not_published(tmp_path, failing):
    """Whichever file fails to close, the others are still closed and nothing appears."""

    class Unclosable:
        def __init__(self, real):
            self.real = real

        def write(self, text):
            self.real.write(text)

        def close(self):
            self.real.close()
            raise OSError("no space left on device")

    with pytest.raises(OSError, match="no space left"):
        with OutputSet(tmp_path, "run", SUFFIXES) as handles:
            real = dict(handles)
            handles[failing] = Unclosable(real[failing])
            for handle in handles.values():
                handle.write("a\n")
    assert all(handle.closed for handle in real.values())
    assert listing(tmp_path) == []


def test_every_file_is_closed_when_the_run_itself_fails(tmp_path):
    with pytest.raises(ValueError, match="bad input"):
        with OutputSet(tmp_path, "run", SUFFIXES) as handles:
            real = dict(handles)
            raise ValueError("bad input")
    assert all(handle.closed for handle in real.values())
    assert listing(tmp_path) == []


def test_a_directory_that_appears_during_the_run_wins(tmp_path):
    """Of two runs given the same new directory, the first to finish publishes."""
    with pytest.raises(OutputError, match="already exists and is not an empty directory"):
        with OutputSet(tmp_path, "run", SUFFIXES) as handles:
            handles["table"].write("slow\n")
            write_set(tmp_path, text="fast")  # another run finishes first
    assert listing(tmp_path) == ["run"]
    assert (tmp_path / "run/run.table.tsv").read_text() == "fast table\n"


def _race(outdir: str, number: int, start, results) -> None:
    start.wait()
    try:
        write_set(Path(outdir), text=f"writer{number}")
        results.put((number, "published"))
    except OutputError:
        results.put((number, "refused"))


def test_racing_runs_publish_exactly_one_complete_directory(tmp_path):
    context = multiprocessing.get_context("spawn")
    start, results = context.Event(), context.Queue()
    writers = [
        context.Process(target=_race, args=(str(tmp_path), number, start, results))
        for number in range(6)
    ]
    for writer in writers:
        writer.start()
    start.set()
    outcomes = dict(results.get(timeout=60) for _ in writers)
    for writer in writers:
        writer.join(timeout=60)
        assert writer.exitcode == 0
    winners = [number for number, outcome in outcomes.items() if outcome == "published"]
    assert len(winners) == 1
    assert listing(tmp_path) == ["run"]
    # both files come from the same writer
    assert (tmp_path / "run/run.table.tsv").read_text() == f"writer{winners[0]} table\n"
    assert (tmp_path / "run/run.summary.json").read_text() == f"writer{winners[0]} summary\n"


CHILD = """
    import sys, time
    from pathlib import Path
    from retrodetector.cli import _exit_on_terminate
    from retrodetector.outputs import OutputSet
    import signal
    if sys.argv[2] == "handler":
        signal.signal(signal.SIGTERM, _exit_on_terminate)
    with OutputSet(Path(sys.argv[1]), "run", {"table": "table.tsv"}) as handles:
        handles["table"].write("partial")
        handles["table"].flush()
        Path(sys.argv[1], "ready").touch()
        time.sleep(60)
"""


def start_child(outdir: Path, mode: str) -> subprocess.Popen:
    child = subprocess.Popen([sys.executable, "-c", textwrap.dedent(CHILD), str(outdir), mode])
    deadline = time.monotonic() + 30
    while not (outdir / "ready").exists():
        assert child.poll() is None and time.monotonic() < deadline
        time.sleep(0.02)
    (outdir / "ready").unlink()
    return child


def test_a_terminated_run_removes_its_staging_directory(tmp_path):
    """The command line turns the termination signal of a scheduler into a normal exit."""
    child = start_child(tmp_path, "handler")
    child.send_signal(signal.SIGTERM)
    assert child.wait(timeout=30) == 128 + signal.SIGTERM
    assert listing(tmp_path) == []


def test_a_killed_run_leaves_only_a_hidden_staging_directory(tmp_path):
    """A kill cannot be handled. What stays behind is hidden and blocks nothing."""
    write_set(tmp_path, prefix="earlier", text="old")
    child = start_child(tmp_path, "none")
    os.kill(child.pid, signal.SIGKILL)
    child.wait(timeout=30)
    (leftover,) = [path for path in tmp_path.iterdir() if path.name != "earlier"]
    assert leftover.name.startswith(".run.tmp-") and not (tmp_path / "run").exists()
    # earlier results are untouched, and the same prefix can be run again at once
    assert (tmp_path / "earlier/earlier.table.tsv").read_text() == "old table\n"
    write_set(tmp_path)
    assert (tmp_path / "run/run.table.tsv").read_text() == "new table\n"
    assert leftover.exists()


def test_staged_directory_is_the_shared_primitive(tmp_path):
    with staged_directory(tmp_path / "plain") as staging:
        (staging / "a.txt").write_text("a")
        (staging / "sub").mkdir()
        (staging / "sub/b.txt").write_text("b")
    assert (tmp_path / "plain/sub/b.txt").read_text() == "b"
    with pytest.raises(OutputError, match="already exists"):
        with staged_directory(tmp_path / "plain"):
            pass


@pytest.mark.parametrize("prefix", ["", ".hidden", "..", "a/b", "a b", "-x"])
def test_prefix_must_be_a_plain_name(tmp_path, prefix):
    with pytest.raises(OutputError, match="invalid prefix"):
        OutputSet(tmp_path, prefix, SUFFIXES)
    assert listing(tmp_path) == []


def test_tsv_text_keeps_one_field_per_value():
    assert tsv_text("plain") == "plain"
    assert tsv_text("a\tb\nc\rd%") == "a%09b%0Ac%0Dd%25"
