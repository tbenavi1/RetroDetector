"""Tests for publishing a set of output files together."""

from __future__ import annotations

import json
import os
import signal
import socket
import subprocess
import sys
import time
from pathlib import Path

import pytest

import retrodetector.outputs as outputs_module
from retrodetector.cli import main
from retrodetector.outputs import (
    ENDED,
    RUNNING,
    UNKNOWN,
    OutputError,
    OutputSet,
    find_reservation,
    recover_output_set,
)

SUFFIXES = {"a": "a.tsv", "b": "b.tsv"}
RESERVATION = ".s.retrodetector-writing"


def write_set(outdir: Path, text: str, suffixes=SUFFIXES, **kwargs) -> None:
    with OutputSet(outdir, "s", suffixes, **kwargs) as handles:
        for handle in handles.values():
            handle.write(text)


def contents(outdir: Path) -> dict[str, str]:
    """Visible files only. Hidden entries are reservations, checked separately."""
    return {p.name: p.read_text() for p in outdir.iterdir() if not p.name.startswith(".")}


def hidden(outdir: Path) -> list[str]:
    return sorted(p.name for p in outdir.iterdir() if p.name.startswith("."))


def ended_process_id() -> int:
    process = subprocess.Popen([sys.executable, "-c", "pass"])
    process.wait()
    return process.pid


def set_owner(outdir: Path, **changes) -> None:
    path = outdir / RESERVATION / "owner.json"
    path.write_text(json.dumps({**json.loads(path.read_text()), **changes}))


def killed_during_replacement(outdir: Path, at_call: int, suffixes=SUFFIXES) -> None:
    """Replace the set in a child process that dies without cleanup.

    It dies at the given os.replace call, or with ``at_call=0`` after publishing
    everything and before releasing its reservation.
    """
    script = f"""
import os, sys
from pathlib import Path
import retrodetector.outputs as outputs
real, calls = os.replace, []
def replace(source, target):
    calls.append(target)
    if len(calls) == {at_call}:
        os._exit(9)
    real(source, target)
outputs.os.replace = replace
if {at_call} == 0:
    outputs.OutputSet._release = lambda self: os._exit(9)
with outputs.OutputSet(Path(sys.argv[1]), "s", {suffixes!r}, overwrite=True) as handles:
    for handle in handles.values():
        handle.write("new")
"""
    subprocess.run([sys.executable, "-c", script, str(outdir)], check=False)


def test_a_set_is_published_only_on_success(tmp_path):
    write_set(tmp_path, "one")
    assert contents(tmp_path) == {"s.a.tsv": "one", "s.b.tsv": "one"}
    with pytest.raises(RuntimeError), OutputSet(tmp_path, "t", SUFFIXES) as handles:
        handles["a"].write("partial")
        raise RuntimeError("work failed")
    assert contents(tmp_path) == {"s.a.tsv": "one", "s.b.tsv": "one"}
    assert hidden(tmp_path) == []


@pytest.mark.parametrize("error", [OSError("disk full"), KeyboardInterrupt()])
def test_a_failed_replacement_puts_the_previous_set_back(tmp_path, monkeypatch, error):
    write_set(tmp_path, "old")
    real_replace = outputs_module.os.replace
    calls = []

    def failing_replace(source, target):
        calls.append(Path(target).name)
        if len(calls) == 4:  # two files set aside, one published, then the failure
            raise error
        real_replace(source, target)

    monkeypatch.setattr(outputs_module.os, "replace", failing_replace)
    with pytest.raises(type(error)):
        write_set(tmp_path, "new", overwrite=True)
    assert len(calls) == 6  # the two restores also went through
    assert contents(tmp_path) == {"s.a.tsv": "old", "s.b.tsv": "old"}
    assert hidden(tmp_path) == []

    monkeypatch.setattr(outputs_module.os, "replace", real_replace)
    write_set(tmp_path, "new", overwrite=True)
    assert contents(tmp_path) == {"s.a.tsv": "new", "s.b.tsv": "new"}


def test_previous_set_is_kept_and_recoverable_when_it_cannot_be_put_back(tmp_path, monkeypatch):
    write_set(tmp_path, "old")
    real_replace = outputs_module.os.replace
    calls = []

    def failing_replace(source, target):
        calls.append(target)
        if 4 <= len(calls) <= 5:  # the publication fails, and so does the first restore
            raise OSError("disk full")
        real_replace(source, target)

    monkeypatch.setattr(outputs_module.os, "replace", failing_replace)
    with pytest.raises(OutputError, match="could not be put back.*recover-outputs"):
        write_set(tmp_path, "new", overwrite=True)
    monkeypatch.setattr(outputs_module.os, "replace", real_replace)
    assert hidden(tmp_path) == [RESERVATION]
    assert contents(tmp_path) == {}  # both old files are in the reservation, not lost

    # the reservation still belongs to this live process, so nobody may clear it
    assert find_reservation(tmp_path, "s").state == RUNNING
    for overwrite in (False, True):
        with pytest.raises(OutputError, match="reserved by another run"):
            write_set(tmp_path, "again", overwrite=overwrite)
    with pytest.raises(OutputError, match="still running"):
        recover_output_set(tmp_path, "s", owner_has_ended=True)

    set_owner(tmp_path, process_id=ended_process_id())
    actions = recover_output_set(tmp_path, "s")
    assert "restored s.a.tsv" in actions and "restored s.b.tsv" in actions
    assert contents(tmp_path) == {"s.a.tsv": "old", "s.b.tsv": "old"}
    assert hidden(tmp_path) == []


@pytest.mark.parametrize("overwrite", [False, True])
def test_a_second_writer_is_refused_while_the_first_is_working(tmp_path, overwrite):
    """Asking to overwrite replaces finished outputs. It never takes a live reservation."""
    with OutputSet(tmp_path, "s", SUFFIXES) as handles:
        handles["a"].write("first")
        with pytest.raises(OutputError, match="reserved by another run.*still working, wait"):
            OutputSet(tmp_path, "s", SUFFIXES, overwrite=overwrite)
        assert find_reservation(tmp_path, "s").owner["process_id"] == os.getpid()
        assert hidden(tmp_path) == [RESERVATION]  # the refused attempt left nothing behind
        # a different prefix in the same directory is unaffected
        with OutputSet(tmp_path, "other", SUFFIXES) as other:
            other["a"].write("x")
    assert contents(tmp_path)["s.a.tsv"] == "first"
    assert hidden(tmp_path) == []


def test_outputs_that_appear_during_a_run_are_not_overwritten(tmp_path):
    with (
        pytest.raises(OutputError, match="appeared in .* while this run was in progress"),
        OutputSet(tmp_path, "s", SUFFIXES) as handles,
    ):
        handles["a"].write("mine")
        (tmp_path / "s.b.tsv").write_text("someone else")
    assert contents(tmp_path) == {"s.b.tsv": "someone else"}
    assert hidden(tmp_path) == []


def test_a_failure_while_reserving_leaves_nothing_behind(tmp_path, monkeypatch):
    def failing_dumps(*args, **kwargs):
        raise OSError("cannot write owner")

    monkeypatch.setattr(outputs_module.json, "dumps", failing_dumps)
    with pytest.raises(OSError, match="cannot write owner"):
        write_set(tmp_path, "one")
    monkeypatch.undo()
    assert list(tmp_path.iterdir()) == []
    write_set(tmp_path, "one")
    assert contents(tmp_path) == {"s.a.tsv": "one", "s.b.tsv": "one"}


@pytest.mark.parametrize("at_call", [1, 2, 3, 4])
def test_a_retry_after_a_killed_replacement_loses_nothing(tmp_path, at_call):
    """The review case: a writer dies while the previous files are set aside.

    Calls 1 and 2 set the two old files aside and calls 3 and 4 publish the new ones.
    Whatever a retry does, the previous complete set must be recoverable.
    """
    write_set(tmp_path, "old")
    killed_during_replacement(tmp_path, at_call)
    assert hidden(tmp_path) == [RESERVATION]
    assert find_reservation(tmp_path, "s").state == ENDED
    before = {p.relative_to(tmp_path) for p in tmp_path.rglob("*") if p.is_file()}

    for overwrite in (False, True):
        with pytest.raises(OutputError, match="That run has ended. Recover its outputs with"):
            write_set(tmp_path, "retry", overwrite=overwrite)
    # the refused retries changed nothing on disk
    assert {p.relative_to(tmp_path) for p in tmp_path.rglob("*") if p.is_file()} == before

    recover_output_set(tmp_path, "s")
    assert contents(tmp_path) == {"s.a.tsv": "old", "s.b.tsv": "old"}
    assert hidden(tmp_path) == []
    write_set(tmp_path, "retry", overwrite=True)
    assert contents(tmp_path) == {"s.a.tsv": "retry", "s.b.tsv": "retry"}


def test_recovery_removes_files_that_only_the_interrupted_run_wrote(tmp_path):
    write_set(tmp_path, "old", suffixes={"a": "a.tsv"})
    # the new run writes a.tsv and b.tsv: one file set aside, then b.tsv is new
    killed_during_replacement(tmp_path, at_call=4, suffixes={"b": "b.tsv", "a": "a.tsv", "c": "c"})
    assert contents(tmp_path) == {"s.b.tsv": "new", "s.a.tsv": "new"}
    actions = recover_output_set(tmp_path, "s")
    assert "removed s.b.tsv, written by the interrupted run" in actions
    assert contents(tmp_path) == {"s.a.tsv": "old"}


def test_a_run_killed_after_publishing_keeps_its_outputs(tmp_path):
    write_set(tmp_path, "old")
    killed_during_replacement(tmp_path, at_call=0)
    assert contents(tmp_path) == {"s.a.tsv": "new", "s.b.tsv": "new"}
    assert hidden(tmp_path) == [RESERVATION]
    assert recover_output_set(tmp_path, "s")[-1].startswith("the interrupted run had finished")
    assert contents(tmp_path) == {"s.a.tsv": "new", "s.b.tsv": "new"}
    assert hidden(tmp_path) == []


def test_recovery_needs_to_know_that_the_owner_has_ended(tmp_path):
    write_set(tmp_path, "old")
    killed_during_replacement(tmp_path, at_call=3)
    set_owner(tmp_path, host="another-node.invalid")
    assert find_reservation(tmp_path, "s").state == UNKNOWN
    with pytest.raises(OutputError, match="cannot tell whether.*--owner-has-ended"):
        recover_output_set(tmp_path, "s")
    assert contents(tmp_path) == {}
    recover_output_set(tmp_path, "s", owner_has_ended=True)
    assert contents(tmp_path) == {"s.a.tsv": "old", "s.b.tsv": "old"}

    # an owner file that cannot be read is treated the same way
    killed_during_replacement(tmp_path, at_call=3)
    (tmp_path / RESERVATION / "owner.json").write_text("not json")
    with pytest.raises(OutputError, match="reserved by another run \\(an owner that cannot"):
        write_set(tmp_path, "retry", overwrite=True)
    with pytest.raises(OutputError, match="cannot tell whether"):
        recover_output_set(tmp_path, "s")
    recover_output_set(tmp_path, "s", owner_has_ended=True)
    assert contents(tmp_path) == {"s.a.tsv": "old", "s.b.tsv": "old"}


def test_a_reused_process_id_does_not_look_like_a_running_owner(tmp_path):
    if not Path("/proc/self/stat").exists():
        pytest.skip("needs /proc to tell processes with the same ID apart")
    write_set(tmp_path, "old")
    killed_during_replacement(tmp_path, at_call=3)
    # the owner's ID now belongs to this live process, which started at another time
    set_owner(tmp_path, process_id=os.getpid())
    assert find_reservation(tmp_path, "s").state == ENDED


def test_an_interrupted_recovery_blocks_writers_and_can_be_finished(tmp_path, monkeypatch):
    write_set(tmp_path, "old")
    killed_during_replacement(tmp_path, at_call=3)

    def failing_restore(outdir, work):
        raise OSError("disk full")

    monkeypatch.setattr(outputs_module, "_restore", failing_restore)
    with pytest.raises(OutputError, match="recovery could not finish.*still in"):
        recover_output_set(tmp_path, "s")
    monkeypatch.undo()
    (recovering,) = hidden(tmp_path)
    assert recovering.startswith(".s.retrodetector-recovering-")

    for overwrite in (False, True):
        with pytest.raises(OutputError, match="recovery .* is in progress or was interrupted"):
            write_set(tmp_path, "retry", overwrite=overwrite)
    assert hidden(tmp_path) == [recovering]

    recover_output_set(tmp_path, "s")
    assert contents(tmp_path) == {"s.a.tsv": "old", "s.b.tsv": "old"}
    assert hidden(tmp_path) == []
    assert recover_output_set(tmp_path, "s") == [f"nothing to recover for prefix 's' in {tmp_path}"]


def test_a_writer_whose_reservation_was_taken_publishes_nothing(tmp_path):
    """If recovery is forced while the owner is in fact alive, the owner must not interfere."""
    first = OutputSet(tmp_path, "s", SUFFIXES)
    handles = first.__enter__()
    handles["a"].write("first")
    set_owner(tmp_path, host="another-node.invalid")  # make its state impossible to check
    recover_output_set(tmp_path, "s", owner_has_ended=True)

    second = OutputSet(tmp_path, "s", SUFFIXES)
    second_handles = second.__enter__()
    second_handles["a"].write("second")
    with pytest.raises(OutputError, match="no longer holds the reservation"):
        first.__exit__(None, None, None)
    assert contents(tmp_path) == {}
    assert find_reservation(tmp_path, "s") is not None  # the second writer's is untouched
    second.__exit__(None, None, None)
    assert contents(tmp_path) == {"s.a.tsv": "second", "s.b.tsv": ""}
    assert hidden(tmp_path) == []


def test_recover_outputs_command(tmp_path, capsys):
    write_set(tmp_path, "old")
    killed_during_replacement(tmp_path, at_call=3)
    set_owner(tmp_path, host="another-node.invalid")
    arguments = ["recover-outputs", "--outdir", str(tmp_path), "--prefix", "s"]
    assert main(arguments) == 2
    message = capsys.readouterr().err
    assert "host another-node.invalid" in message and "Owner state: unknown" in message
    assert "--owner-has-ended" in message
    assert main([*arguments, "--owner-has-ended"]) == 0
    assert "restored s.a.tsv" in capsys.readouterr().err
    assert contents(tmp_path) == {"s.a.tsv": "old", "s.b.tsv": "old"}
    assert main(arguments) == 0
    assert "nothing to recover" in capsys.readouterr().err


def test_owner_records_host_process_and_slurm_job(tmp_path, monkeypatch):
    monkeypatch.setenv("SLURM_JOB_ID", "4242")
    with OutputSet(tmp_path, "s", SUFFIXES):
        reservation = find_reservation(tmp_path, "s")
        assert reservation.state in (RUNNING, UNKNOWN)
        assert reservation.owner["host"] == socket.gethostname()
        assert reservation.owner["process_id"] == os.getpid()
        assert reservation.owner["slurm_job_id"] == "4242"
        assert len(reservation.owner["attempt"]) == 32
        assert "Slurm job 4242" in reservation.describe()


def test_of_writers_that_start_together_exactly_one_gets_the_prefix(tmp_path):
    """Both objects exist before either reserves, which is the overlapping-start case."""
    first = OutputSet(tmp_path, "s", SUFFIXES)
    second = OutputSet(tmp_path, "s", SUFFIXES, overwrite=True)
    with first as handles:
        handles["a"].write("first")
        with pytest.raises(OutputError, match="reserved by another run"):
            second.__enter__()
        assert hidden(tmp_path) == [RESERVATION]
    assert contents(tmp_path)["s.a.tsv"] == "first"

    # the same with real processes that all try at the same moment
    race = tmp_path / "race"
    race.mkdir()
    script = """
import sys, time
from pathlib import Path
from retrodetector.outputs import OutputError, OutputSet
outdir, go = Path(sys.argv[1]), Path(sys.argv[2])
writer = OutputSet(outdir, "s", {"a": "a.tsv"})
Path(str(go) + "." + sys.argv[3]).write_text("")  # ready: constructed, not yet reserved
while not go.exists():
    time.sleep(0.001)
try:
    with writer as handles:
        handles["a"].write(sys.argv[3])
        time.sleep(1.0)
    print("published")
except OutputError:
    print("refused")
"""
    go = tmp_path / "go"
    children = [
        subprocess.Popen(
            [sys.executable, "-c", script, str(race), str(go), f"writer{number}"],
            stdout=subprocess.PIPE,
            text=True,
        )
        for number in range(6)
    ]
    deadline = time.monotonic() + 30
    while len(list(tmp_path.glob("go.writer*"))) < len(children):
        assert time.monotonic() < deadline, "the writers never became ready"
        time.sleep(0.01)
    go.write_text("")
    results = sorted(child.communicate()[0].strip() for child in children)
    assert results == ["published"] + ["refused"] * 5
    assert hidden(race) == []
    assert list(contents(race)) == ["s.a.tsv"]


def test_a_terminated_command_releases_its_reservation(tmp_path):
    """SIGTERM, which a scheduler sends before killing a job, unwinds the output set."""
    table = tmp_path / "junctions.tsv"
    table.write_text("gene_id\ttranscript_id\tjunction_index\tjunction_position\ng\tt\t1\t20\n")
    outdir = tmp_path / "out"
    child = subprocess.Popen(
        [
            sys.executable,
            "-m",
            "retrodetector",
            "junction-evidence",
            "-j",
            str(table),
            "-o",
            str(outdir),
            "--prefix",
            "s",
        ],
        stdin=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    )
    try:
        deadline = time.monotonic() + 20
        while not (outdir / RESERVATION).exists():
            assert time.monotonic() < deadline, "the command never reserved its prefix"
            assert child.poll() is None
            time.sleep(0.01)
        child.send_signal(signal.SIGTERM)
        assert child.wait(timeout=20) == 128 + signal.SIGTERM
    finally:
        child.kill()
        child.stdin.close()
    assert list(outdir.iterdir()) == []
