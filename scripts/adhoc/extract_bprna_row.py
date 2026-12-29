"""Extract a single bpRNA catalogue row from the authors' ZIP for #122, 2026-12-29 UTC.

Read the pinned byte range on stdin. Never execute the SQL or unpack the dataset to disk.
Print a digest by default. With --apply save just the selected line privately.
"""

import argparse
import hashlib
import io
import sys
import zlib
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once

PILOT = REPO_ROOT / ".temp/bprna122"
RANGE_SIZE = 8_156_521
RANGE_SHA256 = "2e16ab3543bd257f61455cae09331b93773c3f3763d9fbb4c85b353d1f6128a5"
ROW_SHA256 = "e5b22e234c57d14d8eca83470c5461bd60470c2eb93d8a43e99d6c1870c92c2e"


def extract(data: bytes) -> bytes:
    """Check the full ZIP range before inflating the RNA table and selecting one line."""
    if len(data) != RANGE_SIZE or hashlib.sha256(data).hexdigest() != RANGE_SHA256:
        raise ValueError("Expected the pinned bpRNA RNA table byte range")
    # This exact member has a 91-byte local header and a 16-byte data descriptor.
    table = zlib.decompress(data[91:-16], -15)
    rows = [line for line in io.BytesIO(table) if b"bpRNA_PDB_9" in line and b"1AM0" in line]
    if len(rows) != 1 or hashlib.sha256(rows[0]).hexdigest() != ROW_SHA256:
        raise ValueError("Expected exactly one matching bpRNA_PDB_9 row")
    return rows[0]


def stage_row(data: bytes, directory: Path, *, apply: bool = False) -> None:
    row = extract(data)
    if apply:
        path = directory / "catalogue.txt"
        save_once(path, row)
        if path.read_bytes() != row:
            raise ValueError("Saved catalogue row changed")
    print("Selected row", len(row), ROW_SHA256)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    stage_row(sys.stdin.buffer.read(RANGE_SIZE + 1), PILOT, apply=args.apply)


if __name__ == "__main__":
    main()
