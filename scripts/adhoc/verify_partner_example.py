"""Validate one private RNA–protein observation for #226, 2026-12-29 UTC.

Compare the saved #213 candidate with a fresh reading of six source files.
Use #214 as a negative control. Emit identifiers and checksums without sequences.
"""

import argparse
import hashlib
import json
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_rnacompete_protein as preference
from scripts.adhoc import verify_uniprot_example as structure
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_sam_ii_family import check_file, check_workspace

DIRECTORY = REPO_ROOT / ".temp/partner226"
# Independently preserved assessment bytes from the two earlier checks.
STRUCTURE_SHA256 = "7d93023017ca40fc2d9219ddc09e353f056c05f3580915cd86bea3ed8e416925"
PREFERENCE_SHA256 = "9b3ed0e59ad87f4c9eba0583974535975018641f2aab38c8480d4f57a6d3c427"


def encoded(record: dict) -> bytes:
    return (json.dumps(record, allow_nan=False, indent=2, sort_keys=True) + "\n").encode()


def reviewed(record: dict, expected: str) -> None:
    if hashlib.sha256(encoded(record)).hexdigest() != expected:
        raise ValueError("Reassess the evidence before changing a reviewed snapshot")


def unique_fields(pairs: list[tuple]) -> dict:
    fields = dict(pairs)
    if len(fields) != len(pairs):
        raise ValueError("Repeated candidate field")
    return fields


class MissingRNA(ValueError):
    """The source names no individual RNA partner."""


def validate_pair(candidate: dict, evidence: dict) -> None:
    """Require direct evidence for this exact pair and all its qualifiers."""
    if "rna" not in evidence:
        raise MissingRNA("This study does not identify an individual RNA partner")
    reviewed(evidence, STRUCTURE_SHA256)
    # The source checker verifies the method and synthetic origin in the deposited file.
    # If its summary starts carrying these fields, review them before adding qualifiers.
    if ("method" in evidence["study"] or "taxon" in evidence["rna"]
            or evidence["rna"].get("synthetic") is not True):
        raise ValueError("Recheck the experimental method and RNA origin")
    # Compare JSON types as well as values (Python treats True and 1 as equal).
    if encoded(candidate) != encoded(evidence):
        raise ValueError("Candidate differs from the verified 2ERR observation")


def negative_control(candidate: dict, control: dict) -> dict:
    """Only a valid preference study against the same reference can serve as the control."""
    reviewed(control, PREFERENCE_SHA256)
    reference = control.get("reference")
    # Only these five fields describe the assay comparison.
    comparison = {
        "reference_span", "matched_residues", "coordinates",
        "alternative_change_spans", "alternative_change_overlaps_span",
    }
    shared = candidate["reference"]
    if (not isinstance(reference, dict) or reference.keys() != shared.keys() | comparison
            or reference["coordinates"] != "one-based inclusive"
            or candidate.get("coordinates") != "one-based inclusive"
            or encoded({key: reference[key] for key in shared}) != encoded(shared)):
        raise ValueError("Control does not share the versioned protein reference")
    try:
        validate_pair(candidate, control)
    except MissingRNA:
        pass
    else:
        raise ValueError("A protein preference was accepted as evidence for a particular RNA")
    study = control["study"]
    return {
        "assay": study["assay"], "experiment": control["material"]["experiment"],
        "pmid": study["primary_pmids"][0], "scope": study["evidence_scope"],
        "displayed": reference["displayed"], "sequence_version": reference["sequence_version"],
        "coordinates": reference["coordinates"], "reference_span": reference["reference_span"],
        "insert_sha256": control["material"]["insert_sha256"],
        "source_sha256": {**control["source_sha256"], **study["sha256"]},
        "assessment_sha256": PREFERENCE_SHA256, "pair_supported": False,
        "reason": "no individual RNA identified", "transcript_binding": study["transcript_binding"],
    }


def run(directory: Path, *, apply: bool = False) -> dict:
    check_workspace(directory)
    path = directory / "candidate.json"
    check_file(path)
    candidate = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_fields)
    evidence = structure.run(directory, apply=False)
    validate_pair(candidate, evidence)
    control = negative_control(candidate, preference.run(directory, apply=False))
    # Use the freshly checked source fields. Never copy candidate text to the result.
    result = {
        "format_version": 1,
        "example": {
            "study": {**evidence["study"], "method": "SOLUTION NMR"},
            "observation": evidence["observation"],
            "coordinates": evidence["coordinates"],
            "rna": {**evidence["rna"], "taxon": None},
            "assayed_protein": evidence["protein"],
            "protein_reference": evidence["reference"],
            "source_sha256": evidence["source_sha256"],
            "assessment_sha256": STRUCTURE_SHA256,
        },
        "negative_control": control,
    }
    if apply:
        output = directory / "assessment.json"
        check_file(output, optional=True)
        save_once(output, encoded(result))
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--apply", action="store_true", help="save one private assessment")
    args = parser.parse_args(argv)
    print(encoded(run(DIRECTORY, apply=args.apply)).decode(), end="")


if __name__ == "__main__":
    main()
