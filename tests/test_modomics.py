"""Exercise the MODOMICS comparison with synthetic responses for #140, 2026-12-29 UTC."""

import hashlib
import json

import pytest

from scripts.adhoc import verify_modomics as pilot


def response(identifier):
    name = "pseudouridine" if identifier == "118" else "pseudouridine-5'-monophosphate"
    return {identifier: {"name": name, "abbrev": "X", "reference_moiety": ["U"]}}


def stage(tmp_path, monkeypatch, identifier, data):
    (tmp_path / f"modification-{identifier}.json").write_bytes(data)
    monkeypatch.setitem(pilot.DIGESTS, identifier, hashlib.sha256(data).hexdigest())


@pytest.fixture
def pair(tmp_path, monkeypatch):
    for identifier in ("118", "185"):
        stage(tmp_path, monkeypatch, identifier, json.dumps(response(identifier)).encode())
    return tmp_path


def test_lookup_only(pair):
    before = set(pair.iterdir())
    result = pilot.run(pair)
    assert set(pair.iterdir()) == before
    assert result == {
        "source": "MODOMICS",
        "retrieved_utc_date": "2026-12-29",
        "release": None,
        "forms_by_id": {"118": "nucleoside", "185": "nucleotide"},
        "shared_abbreviation": True,
        "sha256_by_id": pilot.DIGESTS,
    }


def test_repeat_and_conflict(pair):
    path = pair / "assessment.json"
    expected = pilot.run(pair, apply=True)
    assert path.read_text() == pilot.render(expected)
    assert path.stat().st_mode & 0o777 == 0o600
    inode = path.stat().st_ino
    assert pilot.run(pair, apply=True) == expected
    assert path.stat().st_ino == inode
    path.write_text("keep")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(pair, apply=True)
    assert path.read_text() == "keep"


@pytest.mark.parametrize("identifier", ["118", "185"])
def test_missing_or_changed_input(pair, identifier):
    path = pair / f"modification-{identifier}.json"
    raw = path.read_bytes()
    path.unlink()
    with pytest.raises(FileNotFoundError):
        pilot.run(pair, apply=True)
    assert not (pair / "assessment.json").exists()
    path.write_bytes(raw + b" ")
    with pytest.raises(ValueError, match="SHA-256"):
        pilot.run(pair, apply=True)
    assert not (pair / "assessment.json").exists()


@pytest.mark.parametrize(
    "data",
    [
        b"[]",
        b'{"185":null}',
        b'{"185":{},"185":{}}',
        b'{"185":{"name":"a","name":"b"}}',
        json.dumps(response("118")).encode(),
        json.dumps(response("118") | response("185")).encode(),
    ],
)
def test_ambiguous_or_wrong_response(pair, monkeypatch, data):
    stage(pair, monkeypatch, "185", data)
    with pytest.raises(ValueError):
        pilot.run(pair, apply=True)
    assert not (pair / "assessment.json").exists()


@pytest.mark.parametrize(
    ("field", "wrong"),
    [
        ("name", "pseudouridine"),
        ("name", None),
        ("reference_moiety", ["U", "C"]),
        ("reference_moiety", "U"),
        ("abbrev", None),
        ("abbrev", " "),
        ("abbrev", "Y"),
    ],
)
def test_mismatch_even_if_digest_updated(pair, monkeypatch, field, wrong):
    changed = response("185")
    changed["185"][field] = wrong
    stage(pair, monkeypatch, "185", json.dumps(changed).encode())
    with pytest.raises(ValueError):
        pilot.run(pair, apply=True)
    assert not (pair / "assessment.json").exists()
