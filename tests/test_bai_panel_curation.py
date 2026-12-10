"""The curation of the Bai et al. panel is kept as its curator froze it.

The curator wrote ``SHA256SUMS`` over every deliverable and gave Rhyker the SHA-256 of that list.
These tests ask that the folder in the repository is still that folder: the list has the digest
Rhyker received, every file it names has its checksum, and the folder holds no other file.
They compare the panel with nothing.
"""

import hashlib
from pathlib import Path

FOLDER = Path(__file__).resolve().parents[1] / "docs" / "dev" / "truth-sets" / "bai-panel-curation"
DIGEST_OF_THE_LIST = "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c"
PROTOCOL = FOLDER.parent / "bai-panel-curation-protocol.md"
DIGEST_OF_THE_PROTOCOL = "cb368a6c753da26dcb5f16d27988a43f8f410844c81f47991631c65950595330"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def listed():
    """The checksum of every file that the list names, by its path in the folder."""
    files = {}
    for line in (FOLDER / "SHA256SUMS").read_text().splitlines():
        checksum, name = line.split("  ", 1)
        assert name.startswith("./"), line
        assert name[2:] not in files, name
        files[name[2:]] = checksum
    return files


def test_the_list_is_the_one_the_curator_froze():
    assert digest(FOLDER / "SHA256SUMS") == DIGEST_OF_THE_LIST


def test_every_listed_file_has_its_checksum():
    files = listed()
    assert len(files) == 212
    changed = [name for name, checksum in files.items() if digest(FOLDER / name) != checksum]
    assert changed == []


def test_the_folder_holds_no_other_file():
    present = {
        path.relative_to(FOLDER).as_posix()
        for path in FOLDER.rglob("*")
        if path.is_file() and "__pycache__" not in path.parts
    }
    assert present == set(listed()) | {"SHA256SUMS"}


def test_the_protocol_is_the_one_the_curator_used():
    """The report of the curation records the checksum of the protocol it followed."""
    assert digest(PROTOCOL) == DIGEST_OF_THE_PROTOCOL
    assert DIGEST_OF_THE_PROTOCOL in (FOLDER / "report.md").read_text()
