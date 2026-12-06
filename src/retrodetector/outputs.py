"""Write a group of output files together or not at all.

The files that share a prefix in one directory form an output set. A set is staged in a
temporary directory and moved into place only when the work that fills it has finished
without error. A set that already exists is never mixed with a new one: the run is
refused, or with ``overwrite`` the whole previous set is removed first.
"""

from __future__ import annotations

import os
import re
import shutil
import tempfile
from collections.abc import Iterable
from pathlib import Path
from typing import TextIO

from .errors import RetroDetectorError

_PREFIX = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")


class OutputError(RetroDetectorError):
    """The requested outputs cannot be written safely."""


class OutputSet:
    """Files named ``<prefix>.<suffix>`` in one directory, published as a unit.

    ``suffixes`` maps a short key to the suffix of each file this run writes.
    ``also_owned`` lists suffixes that belong to the same set but are not written by
    this run. They count as existing output and are removed when the set is replaced.

    Problems that can be seen in advance are raised when the object is created, before
    any work is done. Use it as a context manager to get open text handles by key.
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
        self.names = {key: f"{prefix}.{suffix}" for key, suffix in suffixes.items()}
        owned = [*suffixes.values(), *also_owned]
        full_set = [self.outdir / f"{prefix}.{suffix}" for suffix in dict.fromkeys(owned)]
        self._existing = [path for path in full_set if path.exists() or path.is_symlink()]
        blocked = [path for path in self._existing if path.is_symlink() or not path.is_file()]
        if blocked:
            raise OutputError(
                "these output paths exist and are not regular files: "
                + ", ".join(str(path) for path in blocked)
            )
        if self._existing and not overwrite:
            raise OutputError(
                f"outputs with prefix {prefix!r} already exist in {self.outdir} "
                f"({', '.join(path.name for path in self._existing)}). Choose another prefix "
                "or output directory, or replace the whole set with overwrite=True (--force "
                "on the command line)."
            )
        self._staging: Path | None = None
        self._handles: dict[str, TextIO] = {}

    def __enter__(self) -> dict[str, TextIO]:
        self.outdir.mkdir(parents=True, exist_ok=True)
        self._staging = Path(tempfile.mkdtemp(prefix=".retrodetector-", dir=self.outdir))
        try:
            for key, name in self.names.items():
                self._handles[key] = open(self._staging / name, "w")
        except BaseException:
            self._discard()
            raise
        return self._handles

    def __exit__(self, exc_type, exc, traceback) -> None:
        try:
            for handle in self._handles.values():
                handle.close()
            if exc_type is None:
                self._publish()
        finally:
            self._discard()

    def _publish(self) -> None:
        assert self._staging is not None
        for path in self._existing:
            path.unlink()
        published: list[Path] = []
        try:
            for name in self.names.values():
                os.replace(self._staging / name, self.outdir / name)
                published.append(self.outdir / name)
        except OSError:
            for path in published:
                path.unlink(missing_ok=True)
            raise

    def _discard(self) -> None:
        for handle in self._handles.values():
            handle.close()
        self._handles = {}
        if self._staging is not None:
            shutil.rmtree(self._staging, ignore_errors=True)
            self._staging = None


def tsv_text(value: str) -> str:
    """Encode free text for one TSV field. Reverse it with urllib.parse.unquote."""
    return value.replace("%", "%25").replace("\t", "%09").replace("\n", "%0A").replace("\r", "%0D")
