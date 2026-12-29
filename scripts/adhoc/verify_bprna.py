"""Trace bpRNA_PDB_9 to the 1AM0 primary citation for #122, 2026-12-29 UTC.

Use a private bpRNA-1m archive row and RCSB entry response. Report lineage
and unresolved discrepancies only. No SQL execution or position mapping.
"""

import argparse
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

from scripts.adhoc.extract_bprna_row import PILOT, ROW_SHA256
from scripts.adhoc.pilot_io import save_once

# In this row the creation timestamp is the literal token NOW(). It is never evaluated.
VALUE = r"(?:'[^'\r\n]*'|[0-9]+|NOW\(\))"
VALUES = re.compile(rf"{VALUE}(?:,{VALUE})*")
ENTRY_SIZE = 9_895
DIGESTS = {
    "catalogue.txt": ROW_SHA256,
    "entry.json": "37922fb39438d79e63bfd3fade292e96875c30f3cb0779b0647a054a751b303d",
}
CATALOGUE = {
    "rna_Name": "bpRNA_PDB_9",
    "rna_OriginName": "1AM0",
    "rna_Length": "41",
    "rna_NumMolecules": "1",
    "rna_HasPK": "1",
    "rna_OriginPubMedID": "NA",
    "rna_OriginPubMedCentralID": "8700212",
    "rna_OriginURL": "http://www.rcsb.org/pdb/explore/explore.do?structureId=1AM0",
}


def parse_row(text: str) -> dict[str, str]:
    """Read the named fields of this one INSERT line as inert text, including quoted commas."""
    match = re.fullmatch(r"INSERT INTO RNA \(([\w,]+)\) VALUES \(([^\r\n]+)\);\r?\n?", text)
    if not match or not VALUES.fullmatch(match[2]):
        raise ValueError("Expected one RNA table line")
    names = match[1].split(",")
    values = next(csv.reader([match[2]], quotechar="'", strict=True))
    fields = dict(zip(names, values, strict=True))
    if len(fields) != len(names) or any(fields.get(k) != v for k, v in CATALOGUE.items()):
        raise ValueError("Recheck bpRNA metadata, including the two publication fields")
    return fields


def catalogue_fields(text: str) -> dict[str, str]:
    """Keep the original #122 projection free of sequence and description fields."""
    fields = parse_row(text)
    return {key: fields[key] for key in CATALOGUE}


def check_entry(entry: dict, origin: str) -> dict:
    """Require one released RNA polymer and exactly one matching primary citation."""
    ids = entry["rcsb_entry_container_identifiers"]
    revision = entry["rcsb_accession_info"]
    info = entry["rcsb_entry_info"]
    if (
        (entry["rcsb_id"], entry["entry"]["id"], ids["entry_id"]) != (origin,) * 3
        or ids["polymer_entity_ids"] != ["1"]
        or revision["status_code"] != "REL"
        or revision["revision_date"] != "2024-05-22T00:00:00.000+00:00"
    ):
        raise ValueError("Check the released 1AM0 entry and revision")
    for fields, key, expected in (
        (revision, "major_revision", 1),
        (revision, "minor_revision", 4),
        (info, "polymer_entity_count", 1),
        (info, "polymer_entity_count_RNA", 1),
        (info, "deposited_polymer_entity_instance_count", 1),
        (info, "deposited_polymer_monomer_count", 40),
    ):
        if type(fields[key]) is not int or fields[key] != expected:
            raise ValueError(f"Check RCSB {key}")
    primary = [c for c in entry["citation"] if c["id"] == "primary"]
    if len(primary) != 1:
        raise ValueError("Expected exactly one primary citation")
    for citation in (primary[0], entry["rcsb_primary_citation"]):
        if (
            citation["id"] != "primary"
            or type(citation["pdbx_database_id_PubMed"]) is not int
            or citation["pdbx_database_id_PubMed"] != 8700212
            or citation["pdbx_database_id_DOI"] != "10.1038/382183a0"
        ):
            raise ValueError("Recheck primary citation against PubMed")
    return primary[0]


def assess(text: str, entry: dict) -> dict:
    row = catalogue_fields(text)
    primary = check_entry(entry, row["rna_OriginName"])
    return {
        "catalogue": "bpRNA-1m 1.0",
        "annotation": row["rna_Name"],
        "pseudoknot_flag": "catalogue annotation only",
        "archive": row["rna_OriginName"],
        "comparison_revision": "1.4",
        "catalogue_length": int(row["rna_Length"]),
        "deposited_residues": entry["rcsb_entry_info"]["deposited_polymer_monomer_count"],
        "position_mapping": "unresolved (#123)",
        "catalogue_publication_fields": "unresolved (#124)",
        "rcsb_primary_pmid": primary["pdbx_database_id_PubMed"],
        "rcsb_primary_doi": primary["pdbx_database_id_DOI"],
        "independent_studies": 1,
    }


def read_inputs(directory: Path, entry_data: bytes | None = None) -> tuple[str, dict]:
    """Check the original #122 bytes before parsing them for either private assessment."""
    inputs = {}
    for filename, digest in DIGESTS.items():
        if filename == "entry.json" and entry_data is not None:
            data = entry_data
        else:
            data = (directory / filename).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Check SHA-256 for {filename}")
        inputs[filename] = data
    return inputs["catalogue.txt"].decode("ascii"), json.loads(inputs["entry.json"])


def run(directory: Path, *, apply: bool = False, entry_data: bytes | None = None) -> dict:
    """Validate both inputs before saving a streamed API response or the assessment."""
    result = assess(*read_inputs(directory, entry_data))
    result["sha256"] = DIGESTS.copy()
    if apply:
        if entry_data is not None:
            save_once(directory / "entry.json", entry_data)
        payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
        save_once(directory / "assessment.json", payload.encode())
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save validated private inputs and assessment")
    parser.add_argument("--entry-stdin", action="store_true", help="check a fresh RCSB response on stdin")
    args = parser.parse_args()
    # Limit the stream before checking its digest, including one extra byte to catch trailing data.
    incoming = sys.stdin.buffer.read(ENTRY_SIZE + 1) if args.entry_stdin else None
    if incoming is not None and len(incoming) != ENTRY_SIZE:
        raise ValueError("Unexpected RCSB entry size")
    print(json.dumps(run(PILOT, apply=args.apply, entry_data=incoming), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
