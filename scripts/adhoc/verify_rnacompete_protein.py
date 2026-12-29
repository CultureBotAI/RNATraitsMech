"""Check RNCMPT00168 for #214, 2026-12-29 UTC.

Read the private Ray workbook, #106 sources and UniProtKB reference.
Report identifiers, checksums and a reference interval without raw sequences.
"""

import argparse
import hashlib
import io
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_attract as attract
from scripts.adhoc import verify_uniprot_example as uniprot
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_sam_ii_family import check_file, check_workspace

DIRECTORY = REPO_ROOT / ".temp/rnacompete214"
BOOK = "SupplementaryData1_RNAcompete_master_file.xlsx"
DIGESTS = {
    BOOK: "3da82ac06deae33264ff2d49f83cd5302dc9d12ccb559032b84d93fdaf42f261",
    uniprot.UNIPROT: uniprot.DIGESTS[uniprot.UNIPROT],
}
SHEET = "Master List--Plasmid Info"
HEADER = (
    "Motif_ID", "Gene_systematic_ID", "Protein_name", "Species", "Group", "Domains",
    "Construct_AA_seq", "Construct_type", "Plasmid_ID", "Hyb_ID", "Source", "Source_reference",
    "RNAcompete_logo",
)
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def insert(data: bytes) -> str:
    """Read static cells in one pinned worksheet. No formula evaluation or archive extraction."""
    with ZipFile(io.BytesIO(data)) as book:
        strings = ET.fromstring(book.read("xl/sharedStrings.xml")).findall(NS + "si")
        rows = ET.fromstring(book.read("xl/worksheets/sheet2.xml")).findall(f"{NS}sheetData/{NS}row")

    def value(row: ET.Element, column: str) -> str:
        coord = column + row.attrib["r"]
        cells = row.findall(f"{NS}c[@r='{coord}']")
        if len(cells) != 1 or cells[0].find(NS + "f") is not None:
            raise ValueError(f"Expected a single literal cell at {coord}")
        cell = cells[0]
        values = cell.findall(NS + "v")
        raw = values[0].text if len(values) == 1 else None
        if not raw or not raw.isascii() or not raw.isdecimal():
            raise ValueError(f"Expected an integer at {coord}")
        index = int(raw)
        if cell.get("t", "n") == "n" and coord == "J145":
            return str(index)
        if cell.get("t") != "s" or index >= len(strings):
            raise ValueError(f"Expected a shared string at {coord}")
        item = strings[index]
        if len(item) != 1 or item[0].tag != NS + "t" or not item[0].text:
            raise ValueError(f"Expected plain text at {coord}")
        return item[0].text

    if (len(rows) != 245 or [r.get("r") for r in rows] != [str(n) for n in range(1, 246)]
            or tuple(value(rows[0], col) for col in "ABCDEFGHIJKLM") != HEADER):
        raise ValueError("Review the master list layout")
    matches = [row for row in rows[1:] if value(row, "A") == attract.EXPERIMENT]
    if len(matches) != 1 or matches[0].get("r") != "145":
        raise ValueError("Expected one experiment in row 145")
    row = matches[0]
    if tuple(value(row, col) for col in "BCDEFHIJKL") != (
        attract.GENE, "RBFOX1", "Homo_sapiens", "Animal", "RRM", "RBR", "pTH8136", "638",
        "Hughes Lab", "This study",
    ):
        raise ValueError("Recheck the experiment and material")
    sequence = value(row, "G")
    if not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]{169}", sequence):
        raise ValueError("Check the complete reported amino acid field")
    return sequence


def comparison(entry: dict, segment: str) -> dict:
    reference = uniprot.displayed_reference(entry)
    offset = reference.find(segment)
    if offset < 0 or reference.find(segment, offset + 1) >= 0:
        raise ValueError("Expected a unique complete match within the displayed sequence")
    start, end = offset + 1, offset + len(segment)
    if (start, end) != (69, 237):
        raise ValueError("Recheck the one-based reference interval")

    # Check only whether annotated changes overlap. Do not assign alternate coordinates.
    changes = {}
    for feature in entry["features"]:
        if feature["type"] != "Alternative sequence":
            continue
        key = feature["featureId"]
        left, right = (feature["location"][side] for side in ("start", "end"))
        if (key in changes or left["modifier"] != "EXACT" or right["modifier"] != "EXACT"
                or not 1 <= left["value"] <= right["value"] <= len(reference)):
            raise ValueError("Review alternative sequence locations")
        changes[key] = [left["value"], right["value"]]
    products = [iso for note in entry["comments"] if note["commentType"] == "ALTERNATIVE PRODUCTS"
                for iso in note["isoforms"]]
    spans = {}
    for iso in products:
        status = iso["isoformSequenceStatus"]
        if status == "Displayed":
            continue  # Already validated by displayed_reference.
        if status != "Described":
            raise ValueError("Review alternative product status")
        name, = iso["isoformIds"]
        ids = iso["sequenceIds"]
        if name in spans or not ids or not set(ids) <= changes.keys():
            raise ValueError("Review alternative products")
        spans[name] = sorted(changes[key] for key in ids)
    if spans != {
        "Q9NWB1-2": [[1, 9], [302, 310]],
        "Q9NWB1-3": [[226, 253]],
        "Q9NWB1-4": [[1, 9], [302, 310], [358, 383]],
        "Q9NWB1-5": [[1, 9], [302, 310], [332, 397]],
    }:
        raise ValueError("Reassess alternative sequence spans")
    overlap = {
        name: any(left <= end and right >= start for left, right in intervals)
        for name, intervals in spans.items()
    }
    return {
        "accession": "UniProtKB:Q9NWB1", "displayed": "Q9NWB1-1", "release": uniprot.RELEASE,
        "entry_version": entry["entryAudit"]["entryVersion"],
        "sequence_version": entry["entryAudit"]["sequenceVersion"],
        "length": len(reference), "taxon": "NCBITaxon:9606",
        "sequence_sha256": hashlib.sha256(reference.encode("ascii")).hexdigest(),
        "reference_span": [start, end], "coordinates": "one-based inclusive",
        "matched_residues": len(segment), "alternative_change_spans": spans,
        "alternative_change_overlaps_span": overlap,
    }


def run(directory: Path, *, apply: bool = False) -> dict:
    check_workspace(directory)
    for name in (*DIGESTS, *attract.DIGESTS):
        check_file(directory / name)
    inputs = {}
    for name, digest in DIGESTS.items():
        data = (directory / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Check SHA-256 of {name}")
        inputs[name] = data
    study = attract.run(directory)
    segment = insert(inputs[BOOK])
    entry = json.loads(inputs[uniprot.UNIPROT], object_pairs_hook=uniprot.unique_keys)
    result = {
        "study": study,
        "material": {
            "experiment": attract.EXPERIMENT, "sheet": SHEET, "row": 145, "field": "Construct_AA_seq",
            "type": "RBR", "plasmid_id": "pTH8136", "hybridization_id": 638,
            "insert_length": len(segment), "insert_sha256": hashlib.sha256(segment.encode()).hexdigest(),
            "expression_tag": "outside insert comparison, boundaries unresolved",
            "assayed_isoform": None, "paralog_specificity": "unassessed",
        },
        "reference": comparison(entry, segment),
        "source_sha256": DIGESTS.copy(),
    }
    if apply:
        output = directory / "assessment.json"
        check_file(output, optional=True)
        save_once(output, (json.dumps(result, indent=2, sort_keys=True) + "\n").encode())
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--apply", action="store_true", help="save one private result")
    args = parser.parse_args(argv)
    print(json.dumps(run(DIRECTORY, apply=args.apply), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
