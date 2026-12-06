"""Tests for publishing a set of output files together."""

from __future__ import annotations

import json
import os
import socket
import subprocess
import sys
from pathlib import Path

import pytest

import retrodetector.outputs as outputs_module
from retrodetector.outputs import OutputError, OutputSet

SUFFIXES = {"a": "a.tsv", "b": "b.tsv"}


def write_set(outdir: Path, text: str, **kwargs) -> None:
    with OutputSet(outdir, "s", SUFFIXES, **kwargs) as handles:
        for handle in handles.values():
            handle.write(text)


def contents(outdir: Path) -> dict[str, str]:
    return {path.name: path.read_text() for path in outdir.iterdir()}


def test_a_set_is_published_only_on_success(tmp_path):
    write_set(tmp_path, "one")
    assert contents(tmp_path) == {"s.a.tsv": "one", "s.b.tsv": "one"}
    with pytest.raises(RuntimeError), OutputSet(tmp_path, "t", SUFFIXES) as handles:
        handles["a"].write("partial")
        raise RuntimeError("work failed")
    assert contents(tmp_path) == {"s.a.tsv": "one", "s.b.tsv": "one"}


def test_a_failed_replacement_puts_the_previous_set_back(tmp_path, monkeypatch):
    write_set(tmp_path, "old")
    real_replace = outputs_module.os.replace
    calls = []

    def failing_replace(source, target):
        calls.append(Path(target).name)
        if len(calls) == 4:  # two files set aside, one published, then the failure
            raise OSError("disk full")
        real_replace(source, target)

    monkeypatch.setattr(outputs_module.os, "replace", failing_replace)
    with pytest.raises(OSError, match="disk full"):
        write_set(tmp_path, "new", overwrite=True)
    assert len(calls) == 6  # the two restores also went through
    assert contents(tmp_path) == {"s.a.tsv": "old", "s.b.tsv": "old"}

    monkeypatch.setattr(outputs_module.os, "replace", real_replace)
    write_set(tmp_path, "new", overwrite=True)
    assert contents(tmp_path) == {"s.a.tsv": "new", "s.b.tsv": "new"}


def test_previous_set_is_kept_aside_when_it_cannot_be_put_back(tmp_path, monkeypatch):
    write_set(tmp_path, "old")
    real_replace = outputs_module.os.replace
    calls = []

    def failing_replace(source, target):
        calls.append(target)
        if len(calls) >= 4:
            raise OSError("disk full")
        real_replace(source, target)

    monkeypatch.setattr(outputs_module.os, "replace", failing_replace)
    with pytest.raises(OutputError, match="could not be put back"):
        write_set(tmp_path, "new", overwrite=True)
    kept = tmp_path / ".s.retrodetector-writing" / "old"
    assert {path.name: path.read_text() for path in kept.iterdir()} == {
        "s.a.tsv": "old",
        "s.b.tsv": "old",
    }


def test_a_second_writer_is_refused_while_the_first_is_working(tmp_path):
    first = OutputSet(tmp_path, "s", SUFFIXES)
    second = OutputSet(tmp_path, "s", SUFFIXES)  # nothing is published yet, so this is allowed
    with first as handles:
        handles["a"].write("first")
        with pytest.raises(OutputError, match="another run appears to be writing"):
            second.__enter__()
        # a different prefix in the same directory is unaffected
        with OutputSet(tmp_path, "other", SUFFIXES) as other:
            other["a"].write("x")
    assert contents(tmp_path)["s.a.tsv"] == "first"
    # the first writer has finished: the set exists, so the second is refused for that reason
    with pytest.raises(OutputError, match="already exist"):
        second.__enter__()
    assert not (tmp_path / ".s.retrodetector-writing").exists()


def test_outputs_that_appear_during_a_run_are_not_overwritten(tmp_path):
    with pytest.raises(OutputError, match="appeared in .* while this run was in progress"):
        with OutputSet(tmp_path, "s", SUFFIXES) as handles:
            handles["a"].write("mine")
            (tmp_path / "s.b.tsv").write_text("someone else")
    assert contents(tmp_path) == {"s.b.tsv": "someone else"}


def leave_reservation(outdir: Path, host: str, process_id: int) -> Path:
    staging = outdir / ".s.retrodetector-writing"
    staging.mkdir(parents=True)
    (staging / "owner.json").write_text(json.dumps({"host": host, "process_id": process_id}))
    return staging


def ended_process_id() -> int:
    process = subprocess.Popen([sys.executable, "-c", "pass"])
    process.wait()
    return process.pid


def test_a_reservation_left_by_an_ended_run_on_this_host_is_taken_over(tmp_path):
    leave_reservation(tmp_path, socket.gethostname(), ended_process_id())
    write_set(tmp_path, "one")
    assert contents(tmp_path) == {"s.a.tsv": "one", "s.b.tsv": "one"}


def test_other_reservations_need_an_explicit_takeover(tmp_path):
    for outdir, host, process_id in (
        (tmp_path / "other_host", "some-other-host.invalid", ended_process_id()),
        (tmp_path / "still_running", socket.gethostname(), os.getpid()),
    ):
        staging = leave_reservation(outdir, host, process_id)
        with pytest.raises(OutputError, match=r"remove the directory .*\.s\.retrodetector-writing"):
            write_set(outdir, "one")
        assert staging.exists()
        write_set(outdir, "one", overwrite=True)
        assert contents(outdir) == {"s.a.tsv": "one", "s.b.tsv": "one"}
    unreadable = tmp_path / "unreadable"
    (unreadable / ".s.retrodetector-writing").mkdir(parents=True)
    with pytest.raises(OutputError, match="another run appears to be writing"):
        write_set(unreadable, "one")
