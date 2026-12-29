"""Compare one archived bpRNA length with a wwPDB snapshot for #123, 2026-12-29 UTC.

Use the private #122 inputs and one pinned January 2017 PDB file.
Save aggregate counts only on request. Never emit a sequence or a position map.
"""

import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_bprna as pilot
from scripts.adhoc.pilot_io import save_once

DIRECTORY = REPO_ROOT / ".temp/length123"
SNAPSHOT = "pdb1am0.ent.gz"
SIZE = 80_042
SHA256 = "0f50a296212d478184f304af11f0ab0979ef85e02b381c8aacbec3f50c8db799"


def read_polymer(pdb: str) -> str:
    """Read only this snapshot's fixed-column metadata and single SEQRES polymer."""
    lines = pdb.splitlines()
    if not lines or lines[0][:6] != "HEADER" or lines[0][62:66] != "1AM0" or lines[-1].strip() != "END":
        raise ValueError("Expected a complete 1AM0 file")
    revisions = [(line[13:22], line[23:27]) for line in lines if line[:6] == "REVDAT"]
    if revisions != [("24-FEB-09", "1AM0"), ("23-JUL-97", "1AM0")]:
        raise ValueError("Check the snapshot revision records")
    if [line[7:10] for line in lines if line[:6] == "HET   "] != ["AMP"]:
        raise ValueError("Check the separate HET record")
    records = [line for line in lines if line[:6] == "SEQRES"]
    if len(records) != 4:
        raise ValueError("Expected four SEQRES records")
    residues = []
    for serial, line in enumerate(records, 1):
        tokens = line[19:70].split()
        if (
            line[7:10] != f"{serial:3d}"
            or line[11:12] != "A"
            or line[13:17] != "  40"
            or len(tokens) != (13 if serial < 4 else 1)
            or not set(tokens) <= {"A", "C", "G", "U"}
        ):
            raise ValueError("Check SEQRES order, chain, count and residue names")
        residues.extend(tokens)
    return "".join(residues)


def compare(text: str, entry: dict, pdb: str) -> dict:
    """Compare whole strings privately. Symbol case alone has no assigned chemical meaning."""
    prior = pilot.assess(text, entry)
    row = pilot.parse_row(text)
    sequence = row["rna_Sequence"]
    if (
        len(sequence) != prior["catalogue_length"]
        or not re.fullmatch("[ACGUacgu]+", sequence)
        or row["rna_HasLigand"] != "1"
        or row["rna_HasModifiedResidues"] != "0"
    ):
        raise ValueError("Recheck the catalogue string and flags")
    polymer = read_polymer(pdb)
    upper = "".join(c for c in sequence if c.isupper())
    if len(polymer) != prior["deposited_residues"] or upper != polymer:
        raise ValueError("Recheck the two polymer counts and case-sensitive comparison")
    return {
        **prior,
        "snapshot_date": "2017-01-01",
        "snapshot_seqres_count": len(polymer),
        "catalogue_symbols": len(sequence),
        "uppercase_symbols": len(upper),
        "lowercase_symbols": len(sequence) - len(upper),
        "uppercase_subsequence_matches_seqres": True,
        "catalogue_ligand_flag": True,
        "catalogue_modified_residues_flag": False,
        "exact_bprna_input": "unverified",
        "length_difference_cause": "unresolved (#123)",
    }


def run(
    original: Path, directory: Path, *, apply: bool = False, incoming: bytes | None = None
) -> dict:
    """Pin compressed bytes before decompression. Leave the #122 assessment untouched."""
    source = directory / SNAPSHOT
    if incoming is None:
        with source.open("rb") as stream:
            incoming = stream.read(SIZE + 1)
    if len(incoming) != SIZE or hashlib.sha256(incoming).hexdigest() != SHA256:
        raise ValueError("Check the January 2017 snapshot size and SHA-256")
    text, entry = pilot.read_inputs(original)
    result = compare(text, entry, gzip.decompress(incoming).decode("ascii"))
    result["sha256"] = {**pilot.DIGESTS, SNAPSHOT: SHA256}
    if apply:
        save_once(source, incoming)
        payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
        save_once(directory / "assessment.json", payload.encode())
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot-stdin", action="store_true", help="read the compressed file on stdin")
    parser.add_argument("--apply", action="store_true", help="save the validated snapshot and assessment")
    args = parser.parse_args()
    data = sys.stdin.buffer.read(SIZE + 1) if args.snapshot_stdin else None
    result = run(pilot.PILOT, DIRECTORY, apply=args.apply, incoming=data)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
