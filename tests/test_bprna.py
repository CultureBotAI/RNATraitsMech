"""Exercise #122 with synthetic metadata, fake compressed input and private outputs, 2026-12-29."""

import hashlib
import io
import json
import sys
import zlib

import pytest

from scripts.adhoc import extract_bprna_row as archive
from scripts.adhoc import verify_bprna as pilot


def row(**changes):
    fields = {
        "rna_Desc": "example, including commas",
        "rna_Name": "bpRNA_PDB_9",
        "rna_HasPK": "1",
        "rna_Length": "41",
        "rna_NumMolecules": "1",
        "rna_OriginURL": "http://www.rcsb.org/pdb/explore/explore.do?structureId=1AM0",
        "rna_OriginName": "1AM0",
        "rna_OriginPubMedID": "NA",
        "rna_OriginPubMedCentralID": "8700212",
    }
    fields.update(changes)
    values = ",".join(repr(v) for v in fields.values())
    return f"INSERT INTO RNA ({','.join(fields)}) VALUES ({values});\n"


def entry():
    citation = {
        "id": "primary", "pdbx_database_id_PubMed": 8700212, "pdbx_database_id_DOI": "10.1038/382183a0",
    }
    return {
        "entry": {"id": "1AM0"},
        "rcsb_id": "1AM0",
        "rcsb_entry_container_identifiers": {"entry_id": "1AM0", "polymer_entity_ids": ["1"]},
        "rcsb_accession_info": {
            "major_revision": 1, "minor_revision": 4,
            "revision_date": "2024-05-22T00:00:00.000+00:00", "status_code": "REL",
        },
        "rcsb_entry_info": {
            "polymer_entity_count": 1, "polymer_entity_count_RNA": 1,
            "deposited_polymer_entity_instance_count": 1, "deposited_polymer_monomer_count": 40,
            "deposited_modeled_polymer_monomer_count": 16,
        },
        "citation": [{"id": "other"}, citation],
        "rcsb_primary_citation": citation.copy(),
    }


def digest(data):
    return hashlib.sha256(data).hexdigest()


def test_one_study_without_promoting_flags_or_mapping_positions():
    result = pilot.assess(row(), entry())
    assert (result["catalogue_length"], result["deposited_residues"]) == (41, 40)
    assert result["rcsb_primary_pmid"] == 8700212
    assert result["rcsb_primary_doi"] == "10.1038/382183a0"
    assert result["independent_studies"] == 1
    assert result["position_mapping"] == "unresolved (#123)"
    assert result["catalogue_publication_fields"] == "unresolved (#124)"
    assert result["pseudoknot_flag"] == "catalogue annotation only"
    assert "rna_Desc" not in pilot.catalogue_fields(row())


@pytest.mark.parametrize("change", [
    {"rna_Name": "bpRNA_PDB_90"}, {"rna_OriginName": "1ARA"}, {"rna_Length": "40"},
    {"rna_Length": "041"}, {"rna_HasPK": "0"}, {"rna_NumMolecules": "2"},
    {"rna_OriginPubMedID": "8700212", "rna_OriginPubMedCentralID": "NA"},
    {"rna_OriginPubMedCentralID": "NA"}, {"rna_OriginURL": "1AM0"},
])
def test_catalogue_identity_and_unresolved_fields(change):
    with pytest.raises(ValueError):
        pilot.assess(row(**change), entry())


@pytest.mark.parametrize("text", [
    row() + row(), row().replace("rna_Desc", "rna_Name"), row().replace("rna_Desc,", ""),
    row().replace("rna_Length", "other"), "<html>503</html>",
    row(extra="ignored").replace("'ignored'", "1); INSERT INTO RNA (x) VALUES (2"),
    row(a=1, b=2).replace(",1,2);", ",1),(2);"),
    row(extra="ignored").replace("'ignored'", "1) ON DUPLICATE KEY UPDATE rna_Length=abs(2"),
])
def test_malformed_rows(text):
    with pytest.raises(ValueError):
        pilot.catalogue_fields(text)


@pytest.mark.parametrize(("block", "key", "value"), [
    ("entry", "id", "1ARA"), ("rcsb_entry_container_identifiers", "entry_id", "1ARA"),
    ("rcsb_entry_container_identifiers", "polymer_entity_ids", ["1", "2"]),
    ("rcsb_accession_info", "minor_revision", 5), ("rcsb_accession_info", "major_revision", True),
    ("rcsb_accession_info", "revision_date", "2022-01-01"), ("rcsb_accession_info", "status_code", "OBS"),
    ("rcsb_entry_info", "polymer_entity_count_RNA", 0), ("rcsb_entry_info", "polymer_entity_count", 2),
    ("rcsb_entry_info", "deposited_polymer_entity_instance_count", 2),
    ("rcsb_entry_info", "deposited_polymer_monomer_count", 41),
    ("rcsb_entry_info", "deposited_polymer_monomer_count", "40"),
    ("rcsb_primary_citation", "pdbx_database_id_PubMed", 42),
    ("rcsb_primary_citation", "pdbx_database_id_DOI", "other"),
    ("rcsb_primary_citation", "id", "secondary"),
])
def test_entry_conflicts(block, key, value):
    data = entry()
    data[block][key] = value
    with pytest.raises(ValueError):
        pilot.assess(row(), data)


def test_archive_creation_timestamp_is_inert():
    text = row(rna_ID=42, rna_CreationDate="date").replace("'date'", "NOW()")
    assert pilot.catalogue_fields(text) == pilot.CATALOGUE


def test_conflicting_top_level_id():
    data = entry()
    data["rcsb_id"] = "1ARA"
    with pytest.raises(ValueError, match="released"):
        pilot.assess(row(), data)


@pytest.mark.parametrize("case", ["missing", "duplicate", "secondary", "wrong PMID", "wrong DOI"])
def test_primary_citation(case):
    data = entry()
    citations = data["citation"]
    if case == "missing":
        citations.clear()
    elif case == "duplicate":
        citations.append(citations[1])
    elif case == "secondary":
        citations[1]["id"] = "secondary"
    elif case == "wrong PMID":
        citations[1]["pdbx_database_id_PubMed"] = 42
    else:
        citations[1]["pdbx_database_id_DOI"] = "other"
    with pytest.raises(ValueError):
        pilot.assess(row(), data)


@pytest.mark.parametrize("copies", [0, 1, 2])
def test_extract_only_one_exact_row(monkeypatch, copies):
    target = row().encode()
    raw = b"unrelated\n" + target * copies
    chunk = bytes(91) + zlib.compress(raw, wbits=-15) + bytes(16)
    monkeypatch.setattr(archive, "RANGE_SIZE", len(chunk))
    monkeypatch.setattr(archive, "RANGE_SHA256", digest(chunk))
    monkeypatch.setattr(archive, "ROW_SHA256", digest(target))
    if copies == 1:
        assert archive.extract(chunk) == target
        monkeypatch.setattr(archive, "ROW_SHA256", digest(b"other"))
        with pytest.raises(ValueError, match="matching"):
            archive.extract(chunk)
    else:
        with pytest.raises(ValueError, match="matching"):
            archive.extract(chunk)
    with pytest.raises(ValueError, match="range"):
        archive.extract(chunk[:-1] + b"X")
    with pytest.raises(ValueError, match="range"):
        archive.extract(chunk[:-1])


def test_extractor_cli_persists_only_the_checked_row(tmp_path, monkeypatch):
    target = row().encode()
    chunk = bytes(91) + zlib.compress(b"unrelated\n" + target, wbits=-15) + bytes(16)
    monkeypatch.setattr(archive, "RANGE_SIZE", len(chunk))
    monkeypatch.setattr(archive, "RANGE_SHA256", digest(chunk))
    monkeypatch.setattr(archive, "ROW_SHA256", digest(target))
    monkeypatch.setattr(archive, "PILOT", tmp_path)

    def invoke(*args):
        monkeypatch.setattr(sys, "argv", ["extract_bprna_row", *args])
        monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(chunk)))
        archive.main()

    invoke()
    assert not list(tmp_path.iterdir())
    invoke("--apply")
    saved = tmp_path / "catalogue.txt"
    assert list(tmp_path.iterdir()) == [saved]
    assert saved.read_bytes() == target
    assert saved.stat().st_mode & 0o777 == 0o600
    saved.write_bytes(b"original")
    with pytest.raises(ValueError, match="conflicting"):
        invoke("--apply")
    assert saved.read_bytes() == b"original"


@pytest.fixture
def files(tmp_path, monkeypatch):
    for name, data in (("catalogue.txt", row().encode()), ("entry.json", json.dumps(entry()).encode())):
        (tmp_path / name).write_bytes(data)
        monkeypatch.setitem(pilot.DIGESTS, name, digest(data))
    return tmp_path


@pytest.mark.parametrize("filename", ["entry.json", "catalogue.txt"])
def test_missing_and_changed_input(files, filename):
    source = files / filename
    source.write_bytes(b"changed")
    with pytest.raises(ValueError, match="SHA-256"):
        pilot.run(files, apply=True)
    source.unlink()
    with pytest.raises(FileNotFoundError):
        pilot.run(files, apply=True)
    assert not (files / "assessment.json").exists()


def test_retry_api_response_without_partial_files(files):
    path = files / "entry.json"
    data = path.read_bytes()
    path.unlink()
    for bad in (b"", data[:-1], data + b"X"):
        with pytest.raises(ValueError, match="SHA-256"):
            pilot.run(files, entry_data=bad, apply=True)
        assert not path.exists()
        assert not (files / "assessment.json").exists()
    result = pilot.run(files, entry_data=data)
    assert not path.exists()
    assert not (files / "assessment.json").exists()
    assert pilot.run(files, entry_data=data, apply=True) == result
    assert path.read_bytes() == data
    assert path.stat().st_mode & 0o777 == 0o600
    assert pilot.run(files) == result
    path.write_bytes(b"prior input")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(files, entry_data=data, apply=True)
    assert path.read_bytes() == b"prior input"


def test_entry_cli_size_and_persistence(files, monkeypatch):
    path = files / "entry.json"
    data = path.read_bytes().ljust(9_895, b" ")
    path.unlink()
    monkeypatch.setitem(pilot.DIGESTS, "entry.json", digest(data))
    monkeypatch.setattr(pilot, "PILOT", files)

    def invoke(payload, *args):
        monkeypatch.setattr(sys, "argv", ["verify_bprna", "--entry-stdin", *args])
        monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(payload)))
        pilot.main()

    for bad in (data[:-1], data + b"X"):
        with pytest.raises(ValueError, match="entry size"):
            invoke(bad, "--apply")
        assert not path.exists()
        assert not (files / "assessment.json").exists()
    invoke(data)
    assert not path.exists()
    assert not (files / "assessment.json").exists()
    invoke(data, "--apply")
    assert path.read_bytes() == data
    assert json.loads((files / "assessment.json").read_bytes()) == pilot.run(files)


def test_private_output(files):
    out = files / "assessment.json"
    expected = pilot.run(files)
    assert not out.exists()
    assert pilot.run(files, apply=True) == json.loads(out.read_bytes()) == expected
    assert out.stat().st_mode & 0o777 == 0o600
    before = out.stat().st_ino
    assert pilot.run(files, apply=True) == expected
    assert out.stat().st_ino == before
    out.write_bytes(b"prior result")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(files, apply=True)
    assert out.read_bytes() == b"prior result"
