"""Write a group of output files together or not at all.

The files that share a prefix in one directory form an output set.

**Publishing.** A set is staged in a hidden directory and moved into place only when the
work that fills it has finished without error. A set that already exists is never mixed
with a new one: the run is refused, or with ``overwrite`` the whole previous set is
replaced. During a replacement the previous files are set aside, and they are put back
if publishing does not complete.

**Reservation.** While a run works, a hidden directory named
``.<prefix>.retrodetector-writing`` holds the prefix. It appears in one atomic step,
already naming its owner, so of two runs that start together exactly one gets it. Any
existing reservation blocks every other run, whether or not it asks to overwrite.
``overwrite`` is about finished outputs only.

**Recovery.** A run that is killed cannot clean up. Its reservation stays, and may hold
the only copy of the previous outputs. Nothing removes a reservation as a side effect of
an ordinary run. ``recover_output_set`` puts the previous outputs back and then clears
the reservation. It runs only when the owner is known to have ended, or when the caller
states that it has.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import socket
import uuid
from collections.abc import Iterable
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import TextIO

from .errors import RetroDetectorError

_PREFIX = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")

RUNNING = "running"
ENDED = "ended"
UNKNOWN = "unknown"


class OutputError(RetroDetectorError):
    """The requested outputs cannot be written safely."""


def _process_start(process_id: int) -> str | None:
    """A value that differs between two processes that reuse one ID. None if unavailable."""
    try:
        stat = Path(f"/proc/{process_id}/stat").read_text()
        return stat.rsplit(")", 1)[1].split()[19]
    except (OSError, IndexError):
        return None


def _process_exists(process_id: int) -> bool:
    try:
        os.kill(process_id, 0)
    except ProcessLookupError:
        return False
    except OSError:
        return True
    return True


def _reservation_path(outdir: Path, prefix: str) -> Path:
    return outdir / f".{prefix}.retrodetector-writing"


def _recovery_paths(outdir: Path, prefix: str) -> list[Path]:
    return sorted(outdir.glob(f".{prefix}.retrodetector-recovering-*"))


@dataclass(frozen=True)
class Reservation:
    """A reservation found on disk, and what can be established about its owner."""

    path: Path
    owner: dict
    state: str  # RUNNING, ENDED, or UNKNOWN

    def describe(self) -> str:
        if not self.owner:
            return "an owner that cannot be read"
        parts = [f"host {self.owner.get('host')}", f"process {self.owner.get('process_id')}"]
        if self.owner.get("slurm_job_id"):
            parts.append(f"Slurm job {self.owner['slurm_job_id']}")
        if self.owner.get("started"):
            parts.append(f"started {self.owner['started']}")
        return ", ".join(parts)


def find_reservation(outdir: Path, prefix: str) -> Reservation | None:
    """Return the reservation on a prefix, if there is one."""
    path = _reservation_path(Path(outdir), prefix)
    if not path.exists():
        return None
    try:
        owner = json.loads((path / "owner.json").read_text())
        host, process_id = owner["host"], int(owner["process_id"])
    except (OSError, ValueError, KeyError, TypeError):
        return Reservation(path, {}, UNKNOWN)
    if host != socket.gethostname():
        return Reservation(path, owner, UNKNOWN)
    if not _process_exists(process_id):
        return Reservation(path, owner, ENDED)
    recorded, current = owner.get("process_start"), _process_start(process_id)
    if recorded is None or current is None:
        return Reservation(path, owner, UNKNOWN)
    return Reservation(path, owner, RUNNING if recorded == current else ENDED)


class OutputSet:
    """Files named ``<prefix>.<suffix>`` in one directory, published as a unit.

    ``suffixes`` maps a short key to the suffix of each file this run writes.
    ``also_owned`` lists suffixes that belong to the same set but are not written by
    this run. They count as existing output and are removed when the set is replaced.

    An existing set is reported when the object is created. Entering the context
    reserves the prefix and returns open text handles by key, so enter it before any
    long-running work. Leaving it without an error publishes the set.
    """

    def __init__(
        self,
        outdir: Path,
        prefix: str,
        suffixes: dict[str, str],
        *,
        also_owned: Iterable[str] = (),
        overwrite: bool = False,
    ) -> None:
        if not _PREFIX.fullmatch(prefix):
            raise OutputError(
                f"invalid prefix {prefix!r}: use letters, digits, '.', '_', and '-', starting "
                "with a letter or digit"
            )
        self.outdir = Path(outdir)
        self.prefix = prefix
        self.overwrite = overwrite
        self.names = {key: f"{prefix}.{suffix}" for key, suffix in suffixes.items()}
        owned = dict.fromkeys([*suffixes.values(), *also_owned])
        self._owned = [self.outdir / f"{prefix}.{suffix}" for suffix in owned]
        self._attempt = uuid.uuid4().hex
        self._reservation = _reservation_path(self.outdir, prefix)
        self._work = self._reservation / f"work-{self._attempt}"
        self._reserved = False
        self._keep_reservation = False
        self._handles: dict[str, TextIO] = {}
        held = find_reservation(self.outdir, prefix)
        if held is not None:
            # Its files may be partly published, so report the reservation, not the files.
            raise self._reserved_error(held)
        self._existing(started=False)

    def _existing(self, started: bool) -> list[Path]:
        """Return the files of the set that exist, or raise if they must not be touched."""
        existing = [path for path in self._owned if path.exists() or path.is_symlink()]
        blocked = [path for path in existing if path.is_symlink() or not path.is_file()]
        if blocked:
            raise OutputError(
                "these output paths exist and are not regular files: "
                + ", ".join(str(path) for path in blocked)
            )
        if existing and not self.overwrite:
            names = ", ".join(path.name for path in existing)
            if started:
                raise OutputError(
                    f"outputs with prefix {self.prefix!r} appeared in {self.outdir} while this "
                    f"run was in progress ({names}). Nothing was written."
                )
            raise OutputError(
                f"outputs with prefix {self.prefix!r} already exist in {self.outdir} ({names}). "
                "Choose another prefix or output directory, or replace the whole set with "
                "overwrite=True (--force on the command line)."
            )
        return existing

    def _recover_hint(self) -> str:
        return f"retrodetector recover-outputs --outdir {self.outdir} --prefix {self.prefix}"

    def _reserved_error(self, held: Reservation) -> OutputError:
        if held.state == ENDED:
            advice = f"That run has ended. Recover its outputs with: {self._recover_hint()}"
        else:
            advice = (
                "If that run is still working, wait for it. If it has ended, recover its "
                f"outputs with: {self._recover_hint()}"
            )
        return OutputError(
            f"outputs with prefix {self.prefix!r} in {self.outdir} are reserved by another "
            f"run ({held.describe()}). {advice}"
        )

    def _reserve(self) -> None:
        """Claim the prefix in one atomic step, or raise without leaving anything behind."""
        claim = self.outdir / f".{self.prefix}.retrodetector-claim-{self._attempt}"
        try:
            (claim / f"work-{self._attempt}" / "new").mkdir(parents=True)
            (claim / f"work-{self._attempt}" / "old").mkdir()
            owner = {
                "host": socket.gethostname(),
                "process_id": os.getpid(),
                "process_start": _process_start(os.getpid()),
                "attempt": self._attempt,
                "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
                "started": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            }
            (claim / "owner.json").write_text(json.dumps(owner) + "\n")
            try:
                # Renaming onto an existing reservation fails, because it is never empty.
                os.rename(claim, self._reservation)
            except OSError:
                held = find_reservation(self.outdir, self.prefix)
                if held is None:
                    raise
                raise self._reserved_error(held) from None
        except BaseException:
            shutil.rmtree(claim, ignore_errors=True)
            raise
        self._reserved = True

    def _still_reserved(self) -> bool:
        """True while the reservation on disk is the one this object made."""
        held = find_reservation(self.outdir, self.prefix)
        return held is not None and held.owner.get("attempt") == self._attempt

    def __enter__(self) -> dict[str, TextIO]:
        self.outdir.mkdir(parents=True, exist_ok=True)
        self._reserve()
        try:
            if _recovery_paths(self.outdir, self.prefix):
                raise OutputError(
                    f"a recovery of outputs with prefix {self.prefix!r} in {self.outdir} is in "
                    f"progress or was interrupted. Finish it with: {self._recover_hint()}"
                )
            self._existing(started=False)
            for key, name in self.names.items():
                self._handles[key] = open(self._work / "new" / name, "w")
        except BaseException:
            self._release()
            raise
        return self._handles

    def __exit__(self, exc_type, exc, traceback) -> None:
        try:
            for handle in self._handles.values():
                handle.close()
            if exc_type is None:
                self._publish()
        finally:
            self._release()

    def _publish(self) -> None:
        if not self._still_reserved():
            raise OutputError(
                f"this run no longer holds the reservation for prefix {self.prefix!r} in "
                f"{self.outdir}. Nothing was published."
            )
        new, old = self._work / "new", self._work / "old"
        existing = self._existing(started=True)
        journal = {
            "state": "publishing",
            "old": [path.name for path in existing],
            "new": list(self.names.values()),
        }
        _write_journal(self._work, journal)
        set_aside: list[Path] = []
        published: list[Path] = []
        try:
            for path in existing:
                os.replace(path, old / path.name)
                set_aside.append(path)
            for name in self.names.values():
                os.replace(new / name, self.outdir / name)
                published.append(self.outdir / name)
            _write_journal(self._work, {**journal, "state": "done"})
        except BaseException as error:
            # Covers interruption as well as I/O errors: the previous set must come back.
            try:
                for path in published:
                    path.unlink(missing_ok=True)
                for path in set_aside:
                    os.replace(old / path.name, path)
            except BaseException:
                self._keep_reservation = True
                raise OutputError(
                    f"publishing failed ({error}) and the previous outputs could not be put "
                    f"back. They are kept in {old}. Restore them with: {self._recover_hint()}"
                ) from error
            raise

    def _release(self) -> None:
        for handle in self._handles.values():
            handle.close()
        self._handles = {}
        if self._reserved and not self._keep_reservation and self._still_reserved():
            # Rename first, so the prefix is free in one step and never looks half removed.
            released = self.outdir / f".{self.prefix}.retrodetector-released-{self._attempt}"
            try:
                os.rename(self._reservation, released)
            except OSError:
                released = self._reservation
            shutil.rmtree(released, ignore_errors=True)
        self._reserved = False


def _write_journal(work: Path, journal: dict) -> None:
    with open(work / "journal.json", "w") as handle:
        handle.write(json.dumps(journal) + "\n")
        handle.flush()
        os.fsync(handle.fileno())


def _restore(outdir: Path, work: Path) -> list[str]:
    """Return an interrupted publication to the last complete set. Safe to repeat."""
    actions: list[str] = []
    old = work / "old"
    kept = sorted(path.name for path in old.iterdir()) if old.is_dir() else []
    try:
        journal = json.loads((work / "journal.json").read_text())
        state, new_names, had_old = journal["state"], journal["new"], set(journal["old"])
    except (OSError, ValueError, KeyError, TypeError):
        # No readable journal: nothing was published unless files were set aside.
        state, new_names, had_old = "", [], set(kept)
    if state == "done":
        return ["the interrupted run had finished publishing: kept its outputs"]
    for name in new_names:
        if name not in had_old and (outdir / name).exists():
            (outdir / name).unlink()
            actions.append(f"removed {name}, written by the interrupted run")
    for name in kept:
        os.replace(old / name, outdir / name)
        actions.append(f"restored {name}")
    return actions


def recover_output_set(outdir: Path, prefix: str, owner_has_ended: bool = False) -> list[str]:
    """Put back the previous outputs of an interrupted run and clear its reservation.

    Works on the reservation of the prefix and on any recovery that was itself
    interrupted. The reservation is recovered only if its owner is known to have ended:
    it ran on this host and its process is gone. When that cannot be established, for
    example for a run on another host, ``owner_has_ended`` must be true. A reservation
    whose owner is running on this host is never recovered.

    Returns a description of what was done.
    """
    if not _PREFIX.fullmatch(prefix):
        raise OutputError(f"invalid prefix {prefix!r}")
    outdir = Path(outdir)
    actions: list[str] = []
    held = find_reservation(outdir, prefix)
    if held is not None:
        if held.state == RUNNING:
            raise OutputError(
                f"the run that reserved prefix {prefix!r} in {outdir} is still running "
                f"({held.describe()}). Nothing was changed."
            )
        if held.state == UNKNOWN and not owner_has_ended:
            raise OutputError(
                f"cannot tell whether the run that reserved prefix {prefix!r} in {outdir} has "
                f"ended ({held.describe()}). Check that it has, then repeat with "
                "owner_has_ended=True (--owner-has-ended on the command line). Nothing was "
                "changed."
            )
        recovering = outdir / f".{prefix}.retrodetector-recovering-{uuid.uuid4().hex}"
        try:
            os.rename(held.path, recovering)
        except OSError as error:
            raise OutputError(f"could not take the reservation {held.path}: {error}") from None
        actions.append(f"took the reservation of {held.describe()}")
    for recovering in _recovery_paths(outdir, prefix):
        try:
            for work in sorted(recovering.glob("work-*")):
                actions.extend(_restore(outdir, work))
        except OSError as error:
            raise OutputError(
                f"recovery could not finish ({error}). The previous outputs are still in "
                f"{recovering}. Repeat the recovery once the problem is fixed."
            ) from error
        shutil.rmtree(recovering, ignore_errors=True)
    if not actions:
        actions.append(f"nothing to recover for prefix {prefix!r} in {outdir}")
    return actions


def tsv_text(value: str) -> str:
    """Encode free text for one TSV field. Reverse it with urllib.parse.unquote."""
    return value.replace("%", "%25").replace("\t", "%09").replace("\n", "%0A").replace("\r", "%0D")
