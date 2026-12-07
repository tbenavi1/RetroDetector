"""Write the files of one run into a directory that appears only when it is complete.

Every run writes to its own directory, ``<outdir>/<prefix>/``.

**Publishing.** The files are written into a hidden staging directory beside the final
one, named ``.<prefix>.tmp-<random>``. When the work has finished without error and the
files are closed, the staging directory is renamed to its final name. That rename is a
single step, so the final directory either does not exist or holds a complete result.

**No replacing.** A run is refused when its directory already exists and is not empty.
Nothing is ever written into, or moved out of, a directory that holds results. To run
again, choose another prefix or output directory, or remove the old directory.

**Interrupted runs.** A run that fails removes its staging directory. A run that is
killed outright cannot, and leaves it behind. It holds nothing that another run uses,
so it can be deleted once that run has ended.

**Runs that start together.** Two runs given the same new directory both do their work.
The first to finish publishes. The other is refused at the end, and its staging
directory is removed.
"""

from __future__ import annotations

import os
import re
import shutil
import uuid
from collections.abc import Iterator
from contextlib import ExitStack, contextmanager
from pathlib import Path
from typing import TextIO

from .errors import RetroDetectorError

_PREFIX = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")


class OutputError(RetroDetectorError):
    """The outputs cannot be written as requested."""


def _refuse_if_taken(final: Path) -> None:
    if final.is_symlink() or (final.exists() and (not final.is_dir() or any(final.iterdir()))):
        raise OutputError(
            f"{final} already exists and is not an empty directory. Each run writes a new "
            "directory. Choose another prefix or output directory, or remove this one."
        )


@contextmanager
def staged_directory(final: Path) -> Iterator[Path]:
    """Yield a staging directory that becomes ``final`` when the block ends without error.

    ``final`` must not exist yet, or must be an empty directory. On any error, including
    an interrupt, the staging directory is removed and ``final`` is left as it was.
    """
    final = Path(final)
    _refuse_if_taken(final)
    final.parent.mkdir(parents=True, exist_ok=True)
    staging = final.parent / f".{final.name}.tmp-{uuid.uuid4().hex}"
    staging.mkdir()
    try:
        yield staging
        try:
            # replaces an empty directory, and fails if one with content has appeared
            os.rename(staging, final)
        except OSError as error:
            _refuse_if_taken(final)
            raise OutputError(f"could not move the finished outputs to {final}: {error}") from error
    finally:
        shutil.rmtree(staging, ignore_errors=True)


class OutputSet:
    """Text files named ``<prefix>.<suffix>`` in the run directory ``<outdir>/<prefix>/``.

    ``suffixes`` maps a short key to the suffix of each file. A directory that already
    holds results is reported when the object is created, before any work is done.
    Entering the context returns open text handles by key. Leaving it without an error
    closes them and publishes the directory.
    """

    def __init__(self, outdir: Path, prefix: str, suffixes: dict[str, str]) -> None:
        if not _PREFIX.fullmatch(prefix):
            raise OutputError(
                f"invalid prefix {prefix!r}: use letters, digits, '.', '_', and '-', starting "
                "with a letter or digit"
            )
        self.directory = Path(outdir) / prefix
        self.names = {key: f"{prefix}.{suffix}" for key, suffix in suffixes.items()}
        self._handles: dict[str, TextIO] = {}
        self._staged = None
        _refuse_if_taken(self.directory)

    def __enter__(self) -> dict[str, TextIO]:
        self._staged = staged_directory(self.directory)
        staging = self._staged.__enter__()
        try:
            for key, name in self.names.items():
                self._handles[key] = open(staging / name, "w")
        except BaseException as error:
            self.__exit__(type(error), error, error.__traceback__)
            raise
        return self._handles

    def __exit__(self, exc_type, exc, traceback) -> None:
        # Every handle is closed, also after another one has failed to close. An error
        # from any of them reaches the staging directory, which is then not published.
        stack = ExitStack()
        stack.push(self._staged)
        for handle in self._handles.values():
            stack.callback(handle.close)
        stack.__exit__(exc_type, exc, traceback)


def tsv_text(value: str) -> str:
    """Encode free text for one TSV field. Reverse it with urllib.parse.unquote."""
    return value.replace("%", "%25").replace("\t", "%09").replace("\n", "%0A").replace("\r", "%0D")
