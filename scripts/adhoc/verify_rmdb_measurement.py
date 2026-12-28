"""Check one private RMDB measurement for #80 and its conflicting citation, 2026-12-27.

Read the pinned RDAT, article table and Atlas inputs. Print metadata only.
Use --apply to retain the construct and four values in one private JSON file.
"""

import argparse
import hashlib
import json
import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_atlas_loop as atlas
from scripts.adhoc.pilot_io import save_once

PILOT = REPO_ROOT / ".temp/rmdb80"
ACCESSION = "TRP4P6_R1J_0000"
# Catalogue metadata was read manually at the pinned upstream revision.
CATALOGUE_URL = (
    "https://github.com/DasLab/rmdb.github.io/blob/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/"
    f"_entries/{ACCESSION}.md"
)
RDAT = ACCESSION + ".rdat"
TABLE = "PMC5969821-Ta.xml"
DIGESTS = {
    RDAT: "d7c24629da10eabf6dd3bf43953570bd7e416e517a906bb12963d6b9740e9438",
    TABLE: "6262f8ab758b63bcf9c03c7b731d0622765a57dcab79323898e88103ecbeff54",
}
MODIFIERS = {1: "DMS", 2: "CMCT", 3: "1M7"}
SELECTED = 3
LOOP_FIRST_LABEL = 150


def pinned(directory: Path, name: str) -> bytes:
    data = (directory / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGESTS[name]:
        raise ValueError(f"Changed input {name}")
    return data


def fields(text: str) -> dict[str, list[str]]:
    """This one release uses tabs with padding on indexed field names."""
    result = {}
    for line in text.splitlines():
        if not line.strip():
            continue
        key, *values = (part.strip() for part in line.split("\t"))
        if not key or not values or not all(values):
            raise ValueError(f"Empty field name or value for {key!r}")
        if key == "COMMENT":
            if len(values) != 1:
                raise ValueError("Expected one value per COMMENT line")
            result.setdefault(key, []).append(values[0])
        elif key in result:
            raise ValueError(f"Repeated field {key}")
        else:
            result[key] = values
    if "COMMENT" not in result:
        raise ValueError("Missing deposit comments")
    return result


def construct(rows: dict[str, list[str]]) -> tuple[str, str, int, str]:
    """Read the shared coordinate layout of the two #87 deposits, without assigning an ID."""
    if rows["RDAT_VERSION"] != ["0.34"] or rows["NAME"] != ["P4P6 domain of Tetrahymena"]:
        raise ValueError("Unexpected file format or construct name")
    sequence, = rows["SEQUENCE"]
    structure, = rows["STRUCTURE"]
    offset, = map(int, rows["OFFSET"])
    if offset != 71 or not re.fullmatch("[ACGU]{240}", sequence) or len(structure) != len(sequence):
        raise ValueError("Unexpected construct or offset")

    # The vector order comes from SEQPOS. Verify coverage before indexing any value.
    positions = rows["SEQPOS"]
    expected = [f"{base}{i + offset}" for i, base in enumerate(sequence, start=1)]
    if positions != expected[:220]:
        raise ValueError("Unexpected SEQPOS coverage, order or base")

    # The selected loop is bounded by a closing pair in the deposited structure.
    start = LOOP_FIRST_LABEL - offset - 1
    loop = sequence[start:start + 4]
    if structure[start - 1:start + 5] != "(....)":
        raise ValueError("Unexpected deposited loop")
    return sequence, structure, offset, loop


def assay(text: str) -> dict:
    rows = fields(text)
    sequence, structure, offset, loop = construct(rows)
    if loop != "GGAA":
        raise ValueError("Unexpected R1J loop")
    positions = rows["SEQPOS"]
    tags = ("ANNOTATION_DATA", "REACTIVITY", "REACTIVITY_ERROR")
    if {key for key in rows if ":" in key} != {f"{tag}:{i}" for i in MODIFIERS for tag in tags}:
        raise ValueError("Missing or unexpected indexed row")
    for i, modifier in MODIFIERS.items():
        if rows[f"ANNOTATION_DATA:{i}"] != [f"modifier:{modifier}"]:
            raise ValueError("Wrong assay modifier")
        for tag in tags[1:]:
            values = rows[f"{tag}:{i}"]
            if len(values) != len(positions) or not all(math.isfinite(float(v)) for v in values):
                raise ValueError(f"Invalid {tag}:{i} vector")
            if tag == "REACTIVITY_ERROR" and any(float(v) < 0 for v in values):
                raise ValueError("Negative reported error")

    start = LOOP_FIRST_LABEL - offset - 1
    measurements = []
    for index, label in enumerate(positions):
        position = int(label[1:]) - offset
        if start < position <= start + 4:
            measurements.append({
                "seqpos": label,
                "construct_position": position,
                "reactivity": rows[f"REACTIVITY:{SELECTED}"][index],
                "reported_error": rows[f"REACTIVITY_ERROR:{SELECTED}"][index],
            })
    return {
        "accession": ACCESSION, "entry_version": 2, "asset_id": 421587686, "format": "0.34",
        "catalogue_url": CATALOGUE_URL, "comments": rows["COMMENT"],
        "sequence": sequence, "structure": structure, "offset": offset, "interior": loop,
        "annotation": rows["ANNOTATION"], "modifier": MODIFIERS[SELECTED], "row": SELECTED,
        "measurements": measurements,
    }


def paper_conflict(data: bytes) -> dict:
    """Verify the duplicate description without deciding which sample was intended (#87)."""
    try:
        table = ET.fromstring(data)
    except ET.ParseError as exc:
        raise ValueError("Invalid accession table XML") from exc
    if table.tag != "table-wrap" or table.get("id") != "Ta":
        raise ValueError("Wrong accession table")
    labels = {}
    for row in table.findall("./table/tbody/tr"):
        cells = ["".join(cell.itertext()).strip() for cell in row.findall("td")]
        if len(cells) != 2 or not all(cells):
            raise ValueError("Expected two non-empty cells per accession row")
        key, description = cells
        if key in labels:
            raise ValueError("Duplicate accession")
        labels[key] = description
    other = "TRP4P6_C72_0000"
    if ACCESSION not in labels or other not in labels:
        raise ValueError("Missing accession in the published table")
    if labels[ACCESSION] != labels[other] or "GAAA/C7.2" not in labels[ACCESSION]:
        raise ValueError("Reassess the published attribution")
    return {"pmid": "29806027", "table": "Ta", "same_description_as": other, "identity": "unresolved"}


def run(directory: Path, atlas_dir: Path, *, apply: bool = False) -> dict:
    deposit = assay(pinned(directory, RDAT).decode("utf-8"))
    citation = paper_conflict(pinned(directory, TABLE))
    control = atlas.observation(atlas_dir)
    # Compare the actual structure fields, never the survey metadata in rejected_name_join.
    length = control["wwpdb"]["polymer_length"]
    if (length, control["interior"]) != (159, "GAAA"):
        raise ValueError("Unexpected 2R8S control")
    summary = {
        "accession": ACCESSION, "entry_version": 2, "row": SELECTED,
        "positions_checked": len(deposit["measurements"]), "citation": citation,
        "rejected_name_join": control["observation_key"],
    }
    if apply:
        report = {**summary, "deposit": deposit, "sha256": DIGESTS}
        payload = json.dumps(report, indent=2, sort_keys=True) + "\n"
        save_once(directory / "measurement.json", payload.encode())
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save one private measurement")
    args = parser.parse_args()
    print(json.dumps(run(PILOT, atlas.PILOT, apply=args.apply), indent=2))


if __name__ == "__main__":
    main()
