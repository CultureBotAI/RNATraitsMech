"""Offline synthetic checks of the #63 GO activity pilot, 2026-12-27."""

import hashlib
import json
import sys

import pytest

from scripts.adhoc import verify_go_activity as pilot


def ontology():
    blocks = [f"format-version: 1.2\ndata-version: {pilot.VERSION}"]
    for i, term in enumerate(pilot.LINEAGE):
        name = pilot.LABEL if i == 0 else "molecular_function"
        block = f"[Term]\nid: {term}\nname: {name}\nnamespace: molecular_function"
        if i + 1 < len(pilot.LINEAGE):
            block += f"\nis_a: {pilot.LINEAGE[i + 1]} ! parent"
        blocks.append(block)
    return "\n\n".join(blocks)


@pytest.mark.parametrize(
    ("old", "new"),
    [
        (pilot.VERSION, "releases/other"),
        (pilot.LABEL, "another label"),
        ("name: molecular_function\nnamespace", "is_obsolete: true\nnamespace"),
        ("namespace: molecular_function", "namespace: biological_process"),
        ("is_a:", "relationship: part_of"),
        ("id: GO:0004526", "GO:0004526"),
        ("id: GO:0004526", "id: GO:1111111\nalt_id: GO:0004526"),
        ("id: GO:0003674", "id: GO:1111111"),
    ],
)
def test_bad_lineage(old, new):
    with pytest.raises(ValueError):
        pilot.check_lineage(ontology().replace(old, new, 1))


def test_duplicate_term():
    with pytest.raises(ValueError, match="Duplicate"):
        pilot.check_lineage(ontology() + "\n\n" + ontology().split("\n\n")[1])


def test_limits_of_primary_claims():
    assay = pilot.Assay
    m1 = "E. coli M1 RNA"
    assert pilot.assess(assay("6197186", m1, "pre-tRNA", "permissive")) == "cleavage only"
    assert pilot.assess(assay("6197186", "B. subtilis P-RNA", "pre-tRNA", "permissive")) == "cleavage only"
    site = assay("15817565", m1, "pGln U/A", "Fig. 2A")
    assert pilot.assess(site) == "canonical cut observed"
    assert pilot.RNA_CLEAVAGE[site] == (-1, 1, 2)
    for unsupported in (
        assay("6197186", m1, "4.5S precursor", "permissive"),
        assay("6197186", m1, "pre-tRNA", "all conditions"),
        assay("6197186", "protein alone", "pre-tRNA", "permissive"),
        assay("6197186", "Rfam member", "pre-tRNA", "permissive"),
        assay("6197186", m1, "pGln U/A", "Fig. 2A"),
        assay("15817565", "B. subtilis P-RNA", "pGln U/A", "Fig. 2A"),
    ):
        assert pilot.assess(unsupported) == "unsupported"


@pytest.fixture
def staged(tmp_path, monkeypatch):
    monkeypatch.setattr(pilot, "PILOT", tmp_path)
    monkeypatch.setattr(pilot, "ABSTRACT", tmp_path / pilot.ABSTRACT.name)
    for name in pilot.DIGESTS:
        data = ontology().encode() if name == "go-basic.obo" else f"private text for {name}".encode()
        (tmp_path / name).write_bytes(data)
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(sys, "argv", ["verify_go_activity", "--apply"])
    return tmp_path / "assessment.json"


@pytest.mark.parametrize("name", pilot.DIGESTS)
def test_changed_or_missing_input_stops_before_write(staged, name):
    path = staged.parent / name
    path.write_bytes(path.read_bytes() + b"changed")
    with pytest.raises(ValueError, match="Changed source"):
        pilot.main()
    path.unlink()
    with pytest.raises(FileNotFoundError):
        pilot.main()
    assert not staged.exists()


def test_dry_run_repeat_and_conflict(staged, capsys, monkeypatch):
    monkeypatch.setattr(sys, "argv", ["verify_go_activity"])
    pilot.main()
    preview = capsys.readouterr().out
    assert not staged.exists()
    assert "private text" not in preview
    assert len(json.loads(preview)["unsupported_rna_alone_claims"]) == 4
    monkeypatch.setattr(sys, "argv", ["verify_go_activity", "--apply"])
    pilot.main()
    original = staged.stat()
    pilot.main()
    assert staged.read_text() == preview
    assert staged.stat().st_ino == original.st_ino
    staged.write_text("preserve")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.main()
    assert staged.read_text() == "preserve"
