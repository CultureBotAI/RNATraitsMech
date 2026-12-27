# /// script
# requires-python = ">=3.11"
# dependencies = ["linkml-reference-validator @ git+https://github.com/realmarcin/linkml-reference-validator@6b71e7f4b353b5b36000fda03da78b61734e3fc8"]
# ///
"""Issue #4, 2026-12-27. Exercise a pinned validator on one synthetic DOCX cell.

Input is the reviewed test catalog, never a publication. Print a qualification
result or, with --preview-catalog, the deterministic candidate for inspection.
"""

import argparse
import json
import socket
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile, ZipInfo

from linkml_reference_validator.etl.source_locator import extract_docx_tables
from linkml_reference_validator.models import ReferenceValidationConfig
from linkml_reference_validator.validation.supporting_text_validator import SupportingTextValidator

CATALOG = Path("tests/data/synthetic-supplement.json")
PARENT = "PMID:00000000"  # Synthetic only. No identifier lookup.
CELL = "synthetic value amber"
LOCATOR = {"kind": "supplement", "asset_id": "fixture", "version": "v1", "table": 1, "row": 2, "cell": 2}


def encode(value: dict) -> bytes:
    return (json.dumps(value, sort_keys=True, indent=2) + "\n").encode()


def document(value: str, *, extra: str = "") -> bytes:
    """A minimal OOXML table. Fix ZIP metadata across machines and runs."""
    rows = [("Label", "Value"), ("Control", value)]
    xml = '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
    xml += "<w:body><w:tbl>"
    for row in rows:
        xml += "<w:tr>" + "".join(f"<w:tc><w:p><w:r><w:t>{v}</w:t></w:r></w:p></w:tc>" for v in row)
        xml += "</w:tr>"
    if extra:
        # Put unsupported structure in the selected cell, preserving its text.
        start = xml.rindex("<w:tc>") + len("<w:tc>")
        xml = xml[:start] + extra + xml[start:]
    buf = BytesIO()
    with ZipFile(buf, "w") as package:
        member = ZipInfo("word/document.xml")
        member.create_system = 3
        package.writestr(member, xml + "</w:tbl></w:body></w:document>")
    return buf.getvalue()


def catalog(asset: bytes, extraction: bytes) -> bytes:
    return encode({"version": 1, "sources": [{
        "reference": PARENT, "asset_id": "fixture", "version": "v1",
        "asset_path": "table.docx", "asset_sha256": sha256(asset).hexdigest(),
        "extraction_path": "cells.json", "extraction_sha256": sha256(extraction).hexdigest(),
    }]})


def require(condition: bool, message: str) -> None:
    if not condition:
        raise SystemExit(f"Qualification failed: {message}")


def qualify(root: Path, asset: bytes, extraction: bytes, pinned: bytes) -> None:
    doc, cells, index = root / "table.docx", root / "cells.json", root / "catalog.json"
    doc.write_bytes(asset)
    cells.write_bytes(extraction)
    index.write_bytes(pinned)
    (root / "PMID_00000000.md").write_text(
        f"---\nreference_id: {PARENT}\ntitle: Fixture\ncontent_type: full_text\n---\n\n{CELL}\n"
    )
    validator = SupportingTextValidator(ReferenceValidationConfig(
        cache_dir=root, fetch_full_text=False, source_catalog=index,
    ))

    def positive() -> None:
        result = validator.validate(CELL, PARENT, source_locator=LOCATOR)
        require(result.is_valid, result.message)
        entry = json.loads(pinned)["sources"][0]
        expected = {
            "reference": PARENT, "asset_id": "fixture", "version": "v1", "locator": LOCATOR,
            "catalog_sha256": sha256(pinned).hexdigest(), "extractor": "docx-table-cells-v2",
            "asset_sha256": entry["asset_sha256"], "extraction_sha256": entry["extraction_sha256"],
            "selected_sha256": sha256(CELL.encode()).hexdigest(),
        }
        require(result.source_identity == expected, "source identity drift")

    def refuse(reason: str, *, quote: str = CELL, **change) -> None:
        result = validator.validate(quote, PARENT, source_locator={**LOCATOR, **change})
        require(not result.is_valid and reason in result.message, f"expected {reason}, got {result.message}")

    positive()
    require(validator.validate(CELL, PARENT).is_valid, "decoy article was not searchable")
    wrong = validator.validate(CELL, PARENT, source_locator={**LOCATOR, "row": 1})
    require(not wrong.is_valid and bool(wrong.source_identity), "wrong cell or article fallback")
    refuse("does not exist", cell=3)
    refuse("not catalogued", version="v2")
    for retained, raw in ((doc, asset), (cells, extraction)):
        retained.unlink()
        refuse("missing")
        retained.write_bytes(raw)
        positive()

    doc.write_bytes(document("different value"))
    refuse("asset hash mismatch")
    doc.write_bytes(asset)
    positive()
    forged = "edited excerpt"
    altered = extraction.replace(CELL.encode(), forged.encode())
    cells.write_bytes(altered)
    refuse("extraction hash mismatch", quote=forged)
    # A match in the forged projection must still require replay from the DOCX.
    index.write_bytes(catalog(asset, altered))
    refuse("does not replay", quote=forged)
    cells.write_bytes(extraction)
    index.write_bytes(pinned)
    positive()

    for extra, reason in (
        ('<w:tcPr><w:gridSpan w:val="2"/></w:tcPr>', "merged cells"),
        ("<w:tbl><w:tr><w:tc><w:p/></w:tc></w:tr></w:tbl>", "nested or non-body"),
    ):
        variant = document(CELL, extra=extra)
        # Bind the new hashes so the validator must inspect the document structure.
        projection = encode({**json.loads(extraction), "asset_sha256": sha256(variant).hexdigest()})
        doc.write_bytes(variant)
        cells.write_bytes(projection)
        index.write_bytes(catalog(variant, projection))
        refuse(reason)
        doc.write_bytes(asset)
        cells.write_bytes(extraction)
        index.write_bytes(pinned)
        positive()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview-catalog", action="store_true")
    args = parser.parse_args()
    asset = document(CELL)
    projection = encode(extract_docx_tables(asset))
    candidate = catalog(asset, projection)
    if args.preview_catalog:
        print(candidate.decode(), end="")
        return
    pinned = CATALOG.read_bytes()
    require(candidate == pinned, "synthetic asset or extraction differs from the checked-in catalog")
    with TemporaryDirectory() as tmp, patch.object(socket.socket, "connect", side_effect=AssertionError):
        qualify(Path(tmp).resolve(), asset, projection, pinned)
    print(f"Synthetic DOCX controls passed. Catalog SHA-256 {sha256(pinned).hexdigest()}")


if __name__ == "__main__":
    main()
