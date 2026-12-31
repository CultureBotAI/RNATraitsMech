"""Verify private source files for RNA–protein studies, #359, 2026-12-31 UTC.

Read the pinned bytes from one owner-controlled directory. Return the verified
inputs and, where recorded, the release from the matching UniProt response.
"""

import hashlib
from pathlib import Path

from scripts.adhoc.verify_sam_ii_family import check_file, check_workspace


def snapshots(directory: Path, digests: dict[str, str]) -> dict[str, bytes]:
    check_workspace(directory)
    inputs = {}
    for name, expected in digests.items():
        path = directory / name
        check_file(path)
        inputs[name] = path.read_bytes()
        if hashlib.sha256(inputs[name]).hexdigest() != expected:
            raise ValueError(f"Check SHA-256 of {name}")
    return inputs


def release(path: Path, body: bytes, header_digest: str, combined_digest: str) -> str:
    check_file(path)
    block = path.read_bytes()
    if hashlib.sha256(block).hexdigest() != header_digest:
        raise ValueError("Recheck the UniProtKB header block")
    lines = [line for line in block.splitlines(keepends=True)
             if line.partition(b":")[0].lower() == b"x-uniprot-release"]
    if len(lines) != 1 or hashlib.sha256(lines[0] + body).hexdigest() != combined_digest:
        raise ValueError("Recheck UniProtKB release header and response")
    return lines[0].partition(b":")[2].strip().decode("ascii")
