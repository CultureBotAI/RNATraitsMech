"""Offline controls for the single Atlas/2R8S cross-check (#42, 2026-12-26).

Generate minimal synthetic JSON and mmCIF in pytest staging. No downloads.
"""

import gzip
import hashlib
import json
from pathlib import Path

import pytest

from scripts.adhoc import verify_atlas_loop as pilot


def atlas_bytes(loop=pilot.LOOP, group=pilot.GROUP):
    # Deliberately reverse the JSON key order. Atlas positions determine the order.
    positions = {str(i): f"2R8S|1|R|{base}|{148 + i}" for i, base in enumerate("GGAAAC", 1)}
    return json.dumps([{
        "motif_id": group, "alignment": {loop: dict(reversed(positions.items()))}
    }]).encode()


def cif_text():
    residues = {48 + i: base for i, base in enumerate("GGAAAC")}
    polymer = "\n".join(f"1 {i} {residues.get(i, 'N')}" for i in range(1, 160))
    sites = "\n".join(f"1 R {i + 101} {base} A 1 {i} ? ." for i, base in residues.items())
    return f"""data_2R8S
_entry.id 2R8S
loop_
_pdbx_audit_revision_history.data_content_type
_pdbx_audit_revision_history.major_revision
_pdbx_audit_revision_history.minor_revision
_pdbx_audit_revision_history.revision_date
'Structure model' 1 3 2024-10-30
loop_
_entity_poly.entity_id
_entity_poly.type
1 polyribonucleotide
2 polypeptide(L)
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
{polymer}
loop_
_atom_site.pdbx_PDB_model_num
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.label_alt_id
{sites}
1 R 149 G A 1 48 ? .
2 R 150 U Z 2 50 ? .
"""


def stage(directory, monkeypatch, atlas=None, structure=None):
    files = {
        pilot.ATLAS: atlas if atlas is not None else atlas_bytes(),
        pilot.CIF: gzip.compress((structure or cif_text()).encode()),
    }
    for name, data in files.items():
        (directory / name).write_bytes(data)
        # Pin fixture bytes so semantic failure cases reach the parser.
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(data).hexdigest())


def test_dry_run_and_repeat_write(tmp_path, monkeypatch):
    stage(tmp_path, monkeypatch)
    path = tmp_path / "observation.json"
    preview = pilot.run(tmp_path)
    assert not path.exists()
    item = json.loads(preview)
    assert item["candidate_trait"] == pilot.TRAIT
    assert item["atlas"]["loop"] == "HL_2R8S_001"
    assert item["wwpdb"]["model"] == 1
    assert item["wwpdb"]["polymer_length"] == 159
    assert item["wwpdb"]["taxon"] is None
    assert item["observation_key"] == "2R8S/1.3/model-1/entity-1/A/48-53"
    assert [r["auth_seq_id"] for r in item["residues"]] == list(range(149, 155))
    assert [r["label_seq_id"] for r in item["residues"]] == list(range(48, 54))
    assert item["interior"] == "GAAA"
    assert item["rejected_name_join"]["accession"] == "TRP4P6_R1J_0000"
    assert item["rejected_name_join"]["length"] != item["wwpdb"]["polymer_length"]
    assert item["rejected_name_join"]["loop"] != item["interior"]
    assert pilot.run(tmp_path, apply=True) == preview == path.read_text()
    original = path.stat()
    assert pilot.run(tmp_path, apply=True) == preview == path.read_text()
    assert (path.stat().st_ino, path.stat().st_mtime_ns) == (original.st_ino, original.st_mtime_ns)
    assert set(tmp_path.iterdir()) == {path, tmp_path / pilot.ATLAS, tmp_path / pilot.CIF}


def test_conflict_is_preserved(tmp_path, monkeypatch):
    stage(tmp_path, monkeypatch)
    path = tmp_path / "observation.json"
    path.write_text("preexisting")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(tmp_path, apply=True)
    assert path.read_text() == "preexisting"


@pytest.mark.parametrize("name", [pilot.ATLAS, pilot.CIF])
def test_missing_or_changed_bytes(tmp_path, monkeypatch, name):
    stage(tmp_path, monkeypatch)
    source = tmp_path / name
    data = source.read_bytes()
    source.unlink()
    with pytest.raises(FileNotFoundError):
        pilot.run(tmp_path, apply=True)
    source.write_bytes(data[:-1])
    with pytest.raises(ValueError, match="SHA-256"):
        pilot.run(tmp_path, apply=True)
    assert not (tmp_path / "observation.json").exists()


@pytest.mark.parametrize("data", [
    atlas_bytes(loop="HL_2R8S_002"),
    atlas_bytes(group="HL_34789.6"),
    atlas_bytes().replace(b'"6":', b'"7":'),
    atlas_bytes().replace(b'"6":', b'"5":'),
    atlas_bytes().replace(b"|150", b"|150|||A"),
    atlas_bytes().replace(b"|R|", b"|A|"),
    atlas_bytes().replace(b"|1|", b"|2|"),
    atlas_bytes().replace(b"|149", b"|154"),
    atlas_bytes()[:-1] + b"," + atlas_bytes()[1:],
])
def test_reject_wrong_or_ambiguous_atlas_after_checksum(tmp_path, monkeypatch, data):
    stage(tmp_path, monkeypatch, atlas=data)
    with pytest.raises(ValueError, match="Atlas|HL_2R8S_001"):
        pilot.run(tmp_path, apply=True)
    assert not (tmp_path / "observation.json").exists()


@pytest.mark.parametrize(("before", "after"), [
    ("_entry.id 2R8S", "_entry.id OTHER"),
    ("1 3 2024-10-30", "1 2 2024-10-30"),
    ("1 polyribonucleotide", "1 polypeptide(L)"),
    ("1 49 G", "1 49 A"),
    ("1 R 150", "2 R 150"),
    ("1 R 150", "1 r 150"),
    ("150 G A 1", "150 G B 1"),
    ("150 G A 1", "150 G A 2"),
    ("150 G A 1", "150 A A 1"),
    ("151 A A 1 50", "151 A A 1 51"),
    ("1 50 ? .", "1 50 A ."),
    ("1 50 ? .", "1 50 ? B"),
    ("1 R 150 G A 1 49 ? .", "1 R 150 G A 1 49 ? .\n1 R 150 G B 1 49 ? ."),
])
def test_reject_coordinate_mismatch(tmp_path, monkeypatch, before, after):
    text = cif_text()
    assert before in text
    stage(tmp_path, monkeypatch, structure=text.replace(before, after))
    with pytest.raises(ValueError, match="2R8S|RNA|ambiguous|inconsistent|labels|unsupported"):
        pilot.run(tmp_path, apply=True)
    assert not (tmp_path / "observation.json").exists()


def test_reject_non_gnra_when_both_sources_agree(tmp_path, monkeypatch):
    atlas = atlas_bytes().replace(b"|G|150", b"|C|150")
    text = cif_text().replace("1 49 G", "1 49 C").replace("150 G A", "150 C A")
    stage(tmp_path, monkeypatch, atlas=atlas, structure=text)
    with pytest.raises(ValueError, match="do not match GNRA"):
        pilot.run(tmp_path, apply=True)
    assert not (tmp_path / "observation.json").exists()


def test_control_checks_interior_even_on_a_gnra_match(tmp_path, monkeypatch):
    # A different GNRA member would no longer differ from the RMDB loop in the survey.
    atlas = atlas_bytes().replace(b"|A|151", b"|G|151")
    text = cif_text().replace("1 50 A", "1 50 G").replace("151 A A", "151 G A")
    stage(tmp_path, monkeypatch, atlas=atlas, structure=text)
    with pytest.raises(ValueError, match="RMDB"):
        pilot.run(tmp_path, apply=True)
    assert not (tmp_path / "observation.json").exists()


@pytest.mark.parametrize("change", [{"id": "other"}, {"status": "DRAFT"}])
def test_reject_wrong_or_inactive_class(tmp_path, monkeypatch, change):
    stage(tmp_path, monkeypatch)
    trait = pilot.load(pilot.RECORDS_DIR / "gnra_tetraloop.yaml")
    monkeypatch.setattr(pilot, "load", lambda _: trait | change)
    with pytest.raises(ValueError, match="GNRA class"):
        pilot.run(tmp_path, apply=True)
    assert not (tmp_path / "observation.json").exists()


def test_bad_input_cannot_change_an_existing_result(tmp_path, monkeypatch):
    stage(tmp_path, monkeypatch)
    accepted = pilot.run(tmp_path, apply=True)
    stage(tmp_path, monkeypatch, atlas=atlas_bytes(loop="other"))
    with pytest.raises(ValueError, match="HL_2R8S_001"):
        pilot.run(tmp_path, apply=True)
    assert (tmp_path / "observation.json").read_text() == accepted


def test_interrupted_staging_can_be_retried(tmp_path, monkeypatch):
    stage(tmp_path, monkeypatch)
    result = tmp_path / "observation.json"
    original = Path.write_bytes

    def partial_write(path, data):
        original(path, data[:8])
        assert not result.exists()
        raise OSError("disk full")

    with monkeypatch.context() as patch:
        patch.setattr(Path, "write_bytes", partial_write)
        with pytest.raises(OSError, match="disk full"):
            pilot.run(tmp_path, apply=True)
    assert set(tmp_path.iterdir()) == {tmp_path / pilot.ATLAS, tmp_path / pilot.CIF}
    assert pilot.run(tmp_path, apply=True) == result.read_text()


def test_competing_writer_wins_without_overwrite(tmp_path, monkeypatch):
    path = tmp_path / "observation.json"
    link = Path.hardlink_to

    def publish_first(destination, staged):
        destination.write_bytes(b"other result")
        link(destination, staged)

    monkeypatch.setattr(Path, "hardlink_to", publish_first)
    with pytest.raises(ValueError, match="conflicting observation"):
        pilot.save_once(path, b"our result")
    assert path.read_bytes() == b"other result"
    assert list(tmp_path.iterdir()) == [path]
