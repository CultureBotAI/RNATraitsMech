"""Compare private R1J and C72 RDATs with the article table for #87, 2026-12-28 UTC.

Read both deposits, full article XML and table excerpt. Print metadata only.
"""

import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_rmdb_measurement as pilot

COMPARISON = REPO_ROOT / ".temp/rmdb87"
ARTICLE = "PMC5969821.xml"
ARTICLE_SHA256 = "955fae53fb2b4c9ba2616f33a6882bbc7787cc519105311aac268feb34b98a5d"
C72 = "TRP4P6_C72_0000"
C72_SHA256 = "24f538e53fbf2bcfd9058ee2010f892501cd044cba1e0572d051df7730843e60"


def check_article(xml: bytes, excerpt: bytes) -> None:
    """Require the published five-row table to account for all TRP4P6 mentions."""
    root = ET.fromstring(xml)
    tables = root.findall(".//table-wrap[@id='Ta']")
    if root.tag != "article" or len(tables) != 1:
        raise ValueError("Expected a single article table Ta")
    table = tables[0]
    # Concatenate inline text (including tails) and search attributes independently.
    def mentions(value: str) -> int:
        return "".join(value.split()).upper().count("TRP4P6")

    count = mentions("".join(root.itertext()))
    count += sum(mentions(value) for node in root.iter() for value in node.attrib.values())
    if count != 5:
        raise ValueError("Reassess TRP4P6 mentions across the article")

    table.tail = None  # Outside the excerpt, already included in the article-wide search.
    if ET.tostring(table) != ET.tostring(ET.fromstring(excerpt)):
        raise ValueError("Table excerpt differs from the article")
    rows = table.findall("./table/tbody/tr")
    accessions = []
    for row in rows:
        key, description = ("".join(cell.itertext()).strip() for cell in row.findall("td"))
        accessions.append(key)
        if key in (pilot.ACCESSION, C72) and description != (
            "DMS, CMCT, and 1M7 for GAAA/C7.2 receptor"
        ):
            raise ValueError("Reassess the published reagents and label")
    if accessions != [
        "TRP4P6_WT2_0000", C72, "TRP4P6_C7X_0000", pilot.ACCESSION, "TRP4P6_R1J_0001",
    ]:
        raise ValueError("Reassess the five published accessions")


def compare(directory: Path, comparison: Path) -> dict:
    excerpt = pilot.pinned(directory, pilot.TABLE)
    citation = pilot.paper_conflict(excerpt)
    if citation["identity"] != "unresolved" or citation["same_description_as"] != C72:
        raise ValueError("Reassess the publication link")
    xml = (directory / ARTICLE).read_bytes()
    if hashlib.sha256(xml).hexdigest() != ARTICLE_SHA256:
        raise ValueError("Changed article XML")
    check_article(xml, excerpt)
    primary = pilot.pinned(directory, pilot.RDAT)
    other = (comparison / f"{C72}.rdat").read_bytes()
    if hashlib.sha256(other).hexdigest() != C72_SHA256:
        raise ValueError("Changed C72 input")

    # The accession comes from the release asset and digest, never the shared NAME.
    loops = {}
    sequences = {}
    for accession, data in ((pilot.ACCESSION, primary), (C72, other)):
        rows = pilot.fields(data.decode("utf-8"))
        sequences[accession], _, _, loops[accession] = pilot.construct(rows)
    differences = sum(
        left != right for left, right in zip(sequences[pilot.ACCESSION], sequences[C72], strict=True)
    )
    if loops != {pilot.ACCESSION: "GGAA", C72: "GAAA"} or differences < 2:
        raise ValueError("Reassess the deposit comparison")
    return {
        "loops_at_150_153": loops,
        "sequence_differences": differences,
        "citation": citation,
    }


if __name__ == "__main__":
    print(json.dumps(compare(pilot.PILOT, COMPARISON), indent=2))
