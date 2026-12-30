"""Trace the RNAcentral 28.0 type field for one human SRPDB link (#62, 2026-12-30 UTC).

Read five private files. Check release labels and print a metadata-only report.
The exporter joins on the sequence and taxon. Its type column is shared.
"""

import csv
import hashlib
import io
import json
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_family_interval as family
from scripts.adhoc.verify_sam_ii_family import check_file, check_workspace

DIRECTORY = REPO_ROOT / ".temp/srpdb62"
HGNC = "hgnc-28.0.tsv"
ATLAS = "circatlas-28.0-row.tsv"
PEDIA = "circpedia-28.0-row.tsv"
DIGESTS = {
    family.MAPPING: family.DIGESTS[family.MAPPING],
    family.SEQUENCES: family.DIGESTS[family.SEQUENCES],
    HGNC: "1a9d628d7b76e1585220838ed3c4a95a41faacb58ff8b79c4d021d5520bc590b",
    ATLAS: "a7334c0399030e4c491e042e0993ed7da0ed6f86800e1290b4f1056c63af323d",
    PEDIA: "871351d93a6fc35fb5f6d76e40ca4fee8d76bae354a47a606ac30643c6c140c5",
}
# The two range inputs each contain one complete row.
ROWS = {
    family.MAPPING: ("SRPDB", family.EXPERT, "SRP RNA"),
    HGNC: ("HGNC", "HGNC:10038", "RN7SL1"),
    ATLAS: ("CIRCATLAS", "hsa-RN7SL1_0001", "ENSG00000276168.1"),
    PEDIA: ("CIRCPEDIA", "CIRCHSA_RN7SL1_1", "ENSG00000276168.1"),
}


def trace(directory: Path) -> dict:
    check_workspace(directory)
    files = {}
    for name, digest in DIGESTS.items():
        path = directory / name
        check_file(path)
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {name}")
        files[name] = data

    accessions = {}
    types = set()
    for name, (database, accession, gene) in ROWS.items():
        # These four pinned inputs have no quoting. Stop for review if the format changes.
        data = files[name]
        if b'"' in data or b"\r" in data.replace(b"\r\n", b""):
            raise ValueError(f"Unexpected quoting or bare CR in {name}")
        rows = csv.reader(io.StringIO(data.decode(), newline=""), delimiter="\t", quoting=csv.QUOTE_NONE)
        # Select by accession first so changed taxon, URS or labels cannot hide a duplicate.
        matches = [row for row in rows if name in (ATLAS, PEDIA) or row[2:3] == [accession]]
        if len(matches) != 1 or len(matches[0]) != 6:
            raise ValueError(f"Expected one six-column row for {database}")
        row = matches[0]
        if row[:4] != [family.URS, database, accession, family.TAXON] or row[5] != gene:
            raise ValueError(f"Unexpected RNAcentral 28.0 mapping for {database}")
        types.add(row[4])
        accessions[database] = {"accession": row[2], "gene_name_field": row[5], "source": name}

    if types != {"circRNA"}:
        raise ValueError("Unexpected RNAcentral 28.0 type field")
    species_id = f"{family.URS}_{family.TAXON}"
    record = family.fasta_record(files[family.SEQUENCES], species_id)
    description = record.description.removeprefix(record.id).strip()
    if description != "Homo sapiens (human) RNA component of signal recognition particle 7SL1 (RN7SL1)":
        raise ValueError("Unexpected RNAcentral 28.0 species description")

    # Emit the shared label only once. The pinned export code is reviewed in SRPDB_TYPE.md.
    return {
        "release": "28.0",
        "species": {"id": species_id, "rna_type_field": types.pop(), "fasta_description": description},
        "accessions": accessions,
        "type_resolution": "unresolved",
        "sha256": DIGESTS.copy(),
    }


if __name__ == "__main__":
    print(json.dumps(trace(DIRECTORY), sort_keys=True, indent=2))
