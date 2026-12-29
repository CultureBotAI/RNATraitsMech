"""Exercise the MODOMICS comparison with synthetic responses for #140, 2026-12-29 UTC."""

import hashlib
import json

import pytest

from scripts.adhoc import verify_modomics as pilot


def response(identifier):
    name = "pseudouridine" if identifier == "118" else "pseudouridine-5'-monophosphate"
    short_name = "Y" if identifier == "118" else "pY"
    return {identifier: {"name": name, "short_name": short_name, "abbrev": "P", "reference_moiety": ["U"]}}


def stage(tmp_path, monkeypatch, filename, data):
    (tmp_path / filename).write_bytes(data)
    monkeypatch.setitem(pilot.SNAPSHOTS[filename], "sha256", hashlib.sha256(data).hexdigest())


@pytest.fixture
def pair(tmp_path, monkeypatch):
    for identifier in ("118", "185"):
        data = json.dumps(response(identifier)).encode()
        stage(tmp_path, monkeypatch, f"modification-{identifier}.json", data)
        stage(tmp_path, monkeypatch, f"modification-{identifier}.html", f"page {identifier}".encode())
    return tmp_path


def test_lookup_only(pair):
    before = set(pair.iterdir())
    result = pilot.run(pair)
    assert set(pair.iterdir()) == before
    assert result == {
        "source": "MODOMICS",
        "release": None,
        "names_by_id": {"118": "pseudouridine", "185": "pseudouridine-5'-monophosphate"},
        "forms_by_id": {"118": "nucleoside", "185": "nucleotide"},
        "form_basis": "Curator review of full names and reciprocal links on the pinned HTML pages",
        "shared_abbreviation": True,
        "snapshots": pilot.SNAPSHOTS,
    }
    assert {name: pin["retrieved_at"] for name, pin in result["snapshots"].items()} == {
        "modification-118.json": "2026-12-29T03:37:10Z",
        "modification-185.json": "2026-12-29T03:33:34Z",
        "modification-118.html": "2026-12-29T03:45:06Z",
        "modification-185.html": "2026-12-29T03:45:42Z",
    }


def test_explicit_save_only(pair, monkeypatch, capsys):
    monkeypatch.setattr(pilot, "PILOT", pair)
    path = pair / "assessment.json"
    pilot.main([])
    preview = capsys.readouterr().out
    assert json.loads(preview) == pilot.run(pair)
    assert not path.exists()
    for option in ("--a", "--app", "--appl"):
        with pytest.raises(SystemExit) as error:
            pilot.main([option])
        assert error.value.code == 2
        assert not path.exists()
    pilot.main(["--apply"])
    assert path.read_text() == preview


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


@pytest.mark.parametrize("filename", sorted(pilot.SNAPSHOTS))
def test_missing_or_changed_input(pair, filename):
    path = pair / filename
    raw = path.read_bytes()
    path.unlink()
    with pytest.raises(FileNotFoundError):
        pilot.run(pair, apply=True)
    assert not (pair / "assessment.json").exists()
    path.write_bytes(raw + b" ")
    with pytest.raises(ValueError, match="Check SHA-256 for"):
        pilot.run(pair, apply=True)
    assert not (pair / "assessment.json").exists()


def rejected(pair, monkeypatch, data, message):
    stage(pair, monkeypatch, "modification-185.json", data)
    with pytest.raises(ValueError, match=f"^{message}$"):
        pilot.run(pair, apply=True)
    assert not (pair / "assessment.json").exists()


@pytest.mark.parametrize(
    "data",
    [
        b"[]",
        json.dumps(response("118")).encode(),
        json.dumps(response("118") | response("185")).encode(),
    ],
)
def test_wrong_id_set(pair, monkeypatch, data):
    rejected(pair, monkeypatch, data, "Expected only MODOMICS ID 185")


def test_invalid_row(pair, monkeypatch):
    rejected(pair, monkeypatch, b'{"185":null}', "Check chemical name for 185")


@pytest.mark.parametrize("key", ["185", "name"])
def test_duplicate_key_with_valid_last_value(pair, monkeypatch, key):
    valid = json.dumps(response("185"))
    marker = f'"{key}":'
    data = valid.replace(marker, f'{marker} null, {marker}', 1).encode()
    assert json.loads(data) == response("185")
    rejected(pair, monkeypatch, data, "Repeated MODOMICS JSON key")


@pytest.mark.parametrize("wrong", [None, "", " ", " P", "P ", "X"])
def test_same_invalid_abbreviation_on_both_records(pair, monkeypatch, wrong):
    for identifier in ("118", "185"):
        changed = response(identifier)
        changed[identifier]["abbrev"] = wrong
        stage(pair, monkeypatch, f"modification-{identifier}.json", json.dumps(changed).encode())
    with pytest.raises(ValueError, match="^Check abbreviation for 118$"):
        pilot.run(pair, apply=True)
    assert not (pair / "assessment.json").exists()


@pytest.mark.parametrize(
    ("field", "wrong", "reason"),
    [
        ("name", "pseudouridine", "chemical name"),
        ("name", None, "chemical name"),
        ("reference_moiety", ["U", "C"], "reference moiety"),
        ("reference_moiety", "U", "reference moiety"),
        ("abbrev", "Y", "abbreviation"),
        ("short_name", "Y", "short name"),
        ("short_name", None, "short name"),
    ],
)
def test_mismatch_even_if_digest_updated(pair, monkeypatch, field, wrong, reason):
    changed = response("185")
    changed["185"][field] = wrong
    rejected(pair, monkeypatch, json.dumps(changed).encode(), f"Check {reason} for 185")
