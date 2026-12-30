"""Verify one private RNAcentral sequence and Rfam occurrence for #2, 2026-12-30 UTC.

Replay five pinned inputs from #51. Preview, save once, or verify one
metadata-only record. No sequence strings or trait class assignments.
"""

import argparse
import hashlib
import json
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_family_interval as interval
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_sam_ii_family import check_file, check_workspace

DIRECTORY = REPO_ROOT / ".temp/occurrence2"
# SHA-256 of the original #51 comparison. Includes source hashes and both coordinate frames.
COMPARISON_SHA256 = "0660cb13bc220a64e8004bc155f2aa5e7c3f4e48911ece13d6b6b3b2aa39b34c"


def encode(record: dict) -> bytes:
    return (json.dumps(record, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def occurrence(directory: Path) -> dict:
    """Keep the source record, species-specific sequence and family assignment distinct."""
    check_workspace(directory)
    for name in interval.DIGESTS:
        check_file(directory / name)
    files = interval.pinned_files(directory)
    report, sequences = interval.compare_with_digests(files)
    if hashlib.sha256(encode(report)).hexdigest() != COMPARISON_SHA256:
        raise ValueError("Recheck the original family comparison before accepting a new snapshot")
    source = report["ena"]
    central = report["rnacentral"]
    hit = report["rfam"]
    placement = report["placement"]
    digests = report["sha256"]
    return {
        "format_version": 1,
        "comparison_sha256": COMPARISON_SHA256,
        "coordinates": placement["coordinates"],
        "orientation": placement["orientation"],
        "sequence_normalization": "uppercase ASCII with T replaced by U",
        "ena": {
            **source, "sequence_sha256": sequences[interval.SOURCE],
            "evidence": "deposited sequence",
            "source_sha256": {interval.SOURCE: digests[interval.SOURCE]},
            "assembly": None, "structure_chain": None,
        },
        "rnacentral": {
            "release": central["release"], "urs": central["urs"], "taxon": central["taxon"],
            "species_id": central["species_id"], "length": central["length"],
            "sequence_sha256": sequences[interval.SEQUENCES],
            "srpdb_accession": central["srpdb_accession"],
            "evidence": "species FASTA entry and SRPDB mapping",
            "source_sha256": {key: digests[key] for key in (interval.MAPPING, interval.SEQUENCES)},
        },
        "family_hit": {
            "release": hit["release"], "family": hit["family"], "member": hit["member"],
            "strand": hit["strand"], "length": hit["length"],
            "sequence_sha256": sequences[interval.FAMILY],
            "evidence": "Rfam family FASTA membership",
            "source_sha256": {interval.FAMILY: digests[interval.FAMILY]},
        },
        "clan": {
            "release": hit["release"], "accession": hit["clan"], "family_name": interval.FAMILY_NAME,
            "evidence": "family name in Rfam clan table",
            "source_sha256": {interval.CLANS: digests[interval.CLANS]},
        },
        "placement": {
            "evidence": "exact sequence comparison",
            "rnacentral_on_ena": placement["rnacentral_on_ena"],
            "rfam_on_ena": [hit["start"], hit["end"]],
            "rfam_on_rnacentral": placement["rfam_on_rnacentral"],
            "same_extent": placement["same_extent"], "uncovered_3prime": placement["uncovered_3prime"],
        },
        "rna_type": report["type_resolution"],
        "fold_evidence": {"prediction": None, "experimental_observation": None},
    }


def run(directory: Path, *, apply: bool = False, check: bool = False) -> dict:
    if apply and check:
        raise ValueError("Choose either apply or check")
    record = occurrence(directory)
    if apply or check:
        path = directory / "occurrence.json"
        payload = encode(record)
        check_file(path, optional=apply)
        if apply:
            save_once(path, payload)
            check_file(path)
        # A saved artifact must reproduce exactly, including JSON types and field inventory.
        if path.read_bytes() != payload:
            raise ValueError("Saved occurrence differs from the verified source record")
    return record


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--apply", action="store_true", help="save and read back one private record")
    mode.add_argument("--check", action="store_true", help="verify the saved bytes without writing")
    args = parser.parse_args(argv)
    print(encode(run(DIRECTORY, apply=args.apply, check=args.check)).decode(), end="")


if __name__ == "__main__":
    main()
