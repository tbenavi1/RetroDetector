"""Write a group of output files together or not at all.

The files that share a prefix in one directory form an output set.

* A set is staged in a hidden directory and moved into place only when the work that
  fills it has finished without error.
* A set that already exists is never mixed with a new one. The run is refused, or with
  ``overwrite`` the whole previous set is replaced. If the replacement fails partway,
  the previous set is put back.
* The staging directory has a fixed name for each prefix and is created atomically, so
  it also reserves the prefix: a second run that starts while the first is still working
  is refused.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import socket
from collections.abc import Iterable
from pathlib import Path
from typing import TextIO

from .errors import RetroDetectorError

_PREFIX = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")


class OutputError(RetroDetectorError):
    """The requested outputs cannot be written safely."""


def _process_is_gone(process_id: int) -> bool:
    try:
        os.kill(process_id, 0)
    except ProcessLookupError:
        return True
    except OSError:
        return False
    return False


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
        self._staging = self.outdir / f".{prefix}.retrodetector-writing"
        self._reserved = False
        self._keep_staging = False
        self._handles: dict[str, TextIO] = {}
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

    def _reserve(self) -> None:
        try:
            os.mkdir(self._staging)
        except FileExistsError:
            if not (self.overwrite or self._abandoned()):
                raise OutputError(
                    f"another run appears to be writing outputs with prefix {self.prefix!r} "
                    f"in {self.outdir}. If no such run is active, remove the directory "
                    f"{self._staging}, or take over with overwrite=True (--force on the "
                    "command line)."
                ) from None
            shutil.rmtree(self._staging, ignore_errors=True)
            try:
                os.mkdir(self._staging)
            except FileExistsError:
                raise OutputError(
                    f"another run took over the prefix {self.prefix!r} in {self.outdir}"
                ) from None
        self._reserved = True
        owner = {"host": socket.gethostname(), "process_id": os.getpid()}
        (self._staging / "owner.json").write_text(json.dumps(owner) + "\n")
        (self._staging / "new").mkdir()
        (self._staging / "old").mkdir()

    def _abandoned(self) -> bool:
        """True if the staging directory was left by a run on this host that has ended."""
        try:
            owner = json.loads((self._staging / "owner.json").read_text())
            host, process_id = owner["host"], int(owner["process_id"])
        except (OSError, ValueError, KeyError, TypeError):
            return False
        return host == socket.gethostname() and _process_is_gone(process_id)

    def __enter__(self) -> dict[str, TextIO]:
        self.outdir.mkdir(parents=True, exist_ok=True)
        self._reserve()
        try:
            self._existing(started=False)
            for key, name in self.names.items():
                self._handles[key] = open(self._staging / "new" / name, "w")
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
        new, old = self._staging / "new", self._staging / "old"
        set_aside: list[Path] = []
        published: list[Path] = []
        try:
            for path in self._existing(started=True):
                os.replace(path, old / path.name)
                set_aside.append(path)
            for name in self.names.values():
                os.replace(new / name, self.outdir / name)
                published.append(self.outdir / name)
        except OSError as error:
            try:
                for path in published:
                    path.unlink(missing_ok=True)
                for path in set_aside:
                    os.replace(old / path.name, path)
            except OSError:
                self._keep_staging = True
                raise OutputError(
                    f"publishing failed ({error}) and the previous outputs could not be put "
                    f"back. They are in {old}."
                ) from error
            raise

    def _release(self) -> None:
        for handle in self._handles.values():
            handle.close()
        self._handles = {}
        if self._reserved and not self._keep_staging:
            shutil.rmtree(self._staging, ignore_errors=True)
        self._reserved = False


def tsv_text(value: str) -> str:
    """Encode free text for one TSV field. Reverse it with urllib.parse.unquote."""
    return value.replace("%", "%25").replace("\t", "%09").replace("\n", "%0A").replace("\r", "%0D")
