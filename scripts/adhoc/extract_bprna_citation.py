"""Inspect pinned bpRNA-1m Perl ZIP members for #124, 2026-12-29 UTC.

Read one ZIP range from stdin. Save only the selected private text with
--apply. Never run Perl or SQL or persist the full table.
"""

import argparse
import hashlib
import io
import struct
import sys
import zlib

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_bprna_length import check_private

DIRECTORY = REPO_ROOT / ".temp/citation124"
TABLE_SIZE = 7_486_786
TABLE_SHA256 = "494ed5cca16f92fea75f7b04be25d7fc213ee079144159b124bee25dda41f827"
LOADER_SIZE = 3_924
LOADER_SHA256 = "3570ca9ee6d86aaf3793ac6d6f0411eaa65277fc3c9044fcd2aed23c8fc8e359"


def inflate(chunk: bytes, name: str, size: int, digest: str) -> bytes:
    """Read a known local header, raw DEFLATE bytes and trailing ZIP descriptor."""
    if len(chunk) != size or hashlib.sha256(chunk).hexdigest() != digest:
        raise ValueError("Check the pinned ZIP range size and SHA-256")
    filename = f"Load_bpRNA_1m_Perl /{name}".encode("ascii")
    start = 30 + len(filename) + 16
    if (
        chunk[:10] != b"PK\x03\x04\x14\x00\x08\x00\x08\x00"
        or struct.unpack_from("<HH", chunk, 26) != (len(filename), 16)
        or chunk[30 : start - 16] != filename
    ):
        raise ValueError("Check the ZIP member header")
    signature, crc, compressed, expanded = struct.unpack("<4sIII", chunk[-16:])
    data = zlib.decompress(chunk[start:-16], -15)
    if (
        signature != b"PK\x07\x08"
        or compressed != len(chunk) - start - 16
        or expanded != len(data)
        or crc != zlib.crc32(data)
    ):
        raise ValueError("Check ZIP descriptor and CRC")
    return data


def select_row(data: bytes) -> bytes:
    """Require one whole identifier in the tab-separated input."""
    stream = io.BytesIO(data)
    header = stream.readline().rstrip(b"\r\n").split(b"\t")
    if (
        len(header) != 27
        or header[:2] != [b"#rna_ID", b"rna_Name"]
        or header[12:16] != [
            b"rna_OriginName", b"rna_OriginPubMedID", b"rna_OriginURL", b"rna_OriginPubMedCentralID"
        ]
        or header[20] != b"NOW()"
    ):
        raise ValueError("Check citation columns in the table header")
    matches = [line for line in stream if line.split(b"\t", 2)[1:2] == [b"bpRNA_PDB_9"]]
    if len(matches) != 1 or len(matches[0].rstrip(b"\r\n").split(b"\t")) != len(header):
        raise ValueError("Expected one complete bpRNA_PDB_9 input row")
    return matches[0]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("member", choices=("loader", "table"))
    parser.add_argument("--apply", action="store_true", help="save the selected private file")
    args = parser.parse_args()
    if args.member == "loader":
        chunk = sys.stdin.buffer.read(LOADER_SIZE + 1)
        data = inflate(chunk, "loadbpRNA_1m_Data.pl", LOADER_SIZE, LOADER_SHA256)
        path = DIRECTORY / "loader.pl.txt"
    else:
        chunk = sys.stdin.buffer.read(TABLE_SIZE + 1)
        table = inflate(chunk, "bpRNATable.txt", TABLE_SIZE, TABLE_SHA256)
        data = select_row(table)
        path = DIRECTORY / "perl-row.tsv"
    if args.apply:
        check_private(DIRECTORY, directory=True)
        check_private(path)
        save_once(path, data)
    print(path.name, len(data), hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    main()
