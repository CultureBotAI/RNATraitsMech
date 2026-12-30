"""Offline tests for #62 (2026-12-30 UTC) with synthetic content and release labels."""

import gzip
import hashlib
import json

import pytest

from scripts.adhoc import verify_family_interval as family
from scripts.adhoc import verify_srpdb_type as audit

HEADER = ">TEST-SEQUENCE_9606 Homo sapiens (human) RNA component of signal recognition particle 7SL1 (RN7SL1)"
RECORD = HEADER + "\nAAACAACA\n"
LINKS = {
    family.MAPPING: "SRPDB\tHomo.sapi._X01037\t9606\tcircRNA\tSRP RNA",
    audit.HGNC: "HGNC\tHGNC:10038\t9606\tcircRNA\tRN7SL1",
    audit.ATLAS: "CIRCATLAS\thsa-RN7SL1_0001\t9606\tcircRNA\tENSG00000276168.1",
    audit.PEDIA: "CIRCPEDIA\tCIRCHSA_RN7SL1_1\t9606\tcircRNA\tENSG00000276168.1",
}


def stage(folder, monkeypatch, name, data):
    path = folder / name
    path.write_bytes(data)
    path.chmod(0o600)
    # Test semantic checks independently of the public release pins.
    monkeypatch.setitem(audit.DIGESTS, name, hashlib.sha256(data).hexdigest())


@pytest.fixture
def private(tmp_path, monkeypatch):
    monkeypatch.setattr(family, "URS", "TEST-SEQUENCE")
    folder = tmp_path / "private"
    folder.mkdir(mode=0o700)
    for name, fields in LINKS.items():
        data = f"{family.URS}\t{fields}\r\n".encode()
        assert hashlib.sha256(data).hexdigest() != audit.DIGESTS[name]
        stage(folder, monkeypatch, name, data)
    stage(folder, monkeypatch, family.SEQUENCES, gzip.compress(RECORD.encode()))
    return folder


def test_one_shared_type_and_four_distinct_links(private, monkeypatch):
    for name in (family.MAPPING, audit.HGNC):
        unrelated = b"other\tdb\tother-id\t9606\tother type\tother gene\r\n"
        stage(private, monkeypatch, name, unrelated + (private / name).read_bytes())
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in private.iterdir()}
    report = audit.trace(private)
    assert report == {
        "release": "28.0",
        "species": {
            "id": "TEST-SEQUENCE_9606", "rna_type_field": "circRNA",
            "fasta_description": HEADER.split(" ", 1)[1],
        },
        "accessions": {
            db: {"accession": accession, "gene_name_field": gene, "source": name}
            for name, fields in LINKS.items()
            for db, accession, _, _, gene in [fields.split("\t")]
        },
        "type_resolution": "unresolved",
        "sha256": {p.name: hashlib.sha256(info[0]).hexdigest() for p, info in before.items()},
    }
    assert json.dumps(report).count("circRNA") == 1
    assert audit.trace(private) == report
    assert {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in private.iterdir()} == before


@pytest.mark.parametrize("name", LINKS)
@pytest.mark.parametrize("column", range(6))
@pytest.mark.parametrize("replacement", ["wrong", ""])
def test_wrong_field(private, monkeypatch, name, column, replacement):
    row = (private / name).read_text().strip().split("\t")
    row[column] = replacement
    stage(private, monkeypatch, name, "\t".join(row).encode())
    with pytest.raises(ValueError):
        audit.trace(private)


@pytest.mark.parametrize("name", LINKS)
@pytest.mark.parametrize("change", ["swap", "short", "long", "absent", "duplicate", "different_taxon"])
def test_wrong_mapping(private, monkeypatch, name, change):
    original = (private / name).read_text()
    fields = original.strip().split("\t")
    cases = {
        "swap": "\t".join(fields[:4] + fields[4:][::-1]),
        "short": "\t".join(fields[:-1]),
        "long": original.rstrip() + "\textra",
        "absent": "",
        "duplicate": original * 2,
        "different_taxon": original + original.replace("9606", "10090"),
    }
    stage(private, monkeypatch, name, cases[change].encode())
    with pytest.raises(ValueError):
        audit.trace(private)


def test_consistent_but_changed_type(private, monkeypatch):
    for name in LINKS:
        changed = (private / name).read_bytes().replace(b"circRNA", b"ncRNA")
        stage(private, monkeypatch, name, changed)
    with pytest.raises(ValueError, match="type field"):
        audit.trace(private)


@pytest.mark.parametrize("record", [
    RECORD.replace("9606", "10090"), RECORD.replace("RN7SL1", "other"),
    RECORD.replace(HEADER, ">TEST-SEQUENCE_9606"), RECORD + RECORD,
])
def test_wrong_species_description(private, monkeypatch, record):
    stage(private, monkeypatch, family.SEQUENCES, gzip.compress(record.encode()))
    with pytest.raises(ValueError):
        audit.trace(private)


@pytest.mark.parametrize("name", list(audit.DIGESTS))
def test_source_guards(private, name):
    path = private / name
    target = path.rename(private / "actual")
    with pytest.raises(FileNotFoundError):
        audit.trace(private)
    path.symlink_to(target)
    with pytest.raises(ValueError, match="private regular file"):
        audit.trace(private)
    path.unlink()
    target.rename(path)
    path.chmod(0o640)
    with pytest.raises(ValueError, match="private regular file"):
        audit.trace(private)
    path.chmod(0o600)
    path.write_bytes(b"changed")
    with pytest.raises(ValueError, match="SHA-256"):
        audit.trace(private)


@pytest.mark.parametrize("name", [audit.ATLAS, audit.PEDIA])
def test_extra_unrelated_row_in_range(private, monkeypatch, name):
    other = b"other\tdb\tother-id\t9606\tcircRNA\tother gene\r\n"
    stage(private, monkeypatch, name, (private / name).read_bytes() + other)
    with pytest.raises(ValueError, match="one six-column row"):
        audit.trace(private)


@pytest.mark.parametrize("name", LINKS)
@pytest.mark.parametrize("replacement", [b'"circRNA"', b'"circRNA', b"circRNA\r"])
def test_literal_type_field(private, monkeypatch, name, replacement):
    data = (private / name).read_bytes().replace(b"circRNA", replacement)
    stage(private, monkeypatch, name, data)
    with pytest.raises(ValueError, match="quoting or bare CR"):
        audit.trace(private)


@pytest.mark.parametrize("name", list(audit.DIGESTS))
def test_reject_hard_links(private, name):
    (private.parent / "copy").hardlink_to(private / name)
    with pytest.raises(ValueError, match="private regular file"):
        audit.trace(private)


def test_workspace_identity(private):
    link = private.parent / "link"
    with pytest.raises(FileNotFoundError):
        audit.trace(link)
    assert not link.exists()
    link.symlink_to(private, target_is_directory=True)
    with pytest.raises(ValueError, match="redirected paths"):
        audit.trace(link)


@pytest.mark.parametrize("permissions", [0o740, 0o720, 0o710, 0o704, 0o702, 0o701, 0o755])
def test_workspace_permissions(private, permissions):
    private.chmod(permissions)
    with pytest.raises(ValueError, match="private staging"):
        audit.trace(private)
