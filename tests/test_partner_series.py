"""Check the #359 read-only series receipt using synthetic replay data, 2026-12-31 UTC."""

from copy import deepcopy
from types import SimpleNamespace

import pytest

from scripts import adhoc
from scripts.adhoc import verify_partner_series as series


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    root = tmp_path.resolve()
    results = {}
    calls = []

    def reader(name):
        def replay(directory, *, apply):
            assert directory == root / name and apply is False
            calls.append(name)
            return deepcopy(results[name])
        return replay

    for name, (version, revision, (pmid, doi, pdb, accession)) in series.STUDIES.items():
        (root / name).mkdir(mode=0o700)
        example = {
            "study": {"pmid": pmid, "doi": doi, "pdb": pdb, "revision": revision, "method": "test"},
            "coordinates": "one-based inclusive",
            "rna": {"label_span": [1, 3], "sequence_sha256": "1" * 64, "taxon": None, "transcript": None},
            "assayed_protein": {
                "label_span": [2, 6], "reference_span": [10, 14], "segment_sha256": "2" * 64,
                "assayed_isoform": None, "matched_residues": 3 if name == "partner359" else 5,
            },
            "protein_reference": {
                "accession": accession, "entry_version": 3, "sequence_version": 1, "release": "test",
                "length": 60, "sequence_sha256": "3" * 64,
            },
            "source_sha256": {"entry": "4" * 64, "deposit": "5" * 64, "paper": "6" * 64},
        }
        results[name] = {"format_version": version, "example": example}
    results["partner359"]["example"]["assayed_protein"]["differences"] = [
        {"label_position": 3}, {"label_position": 5}
    ]
    results["partner226"]["negative_control"] = {"pair_supported": False}
    results["partner226"]["example"]["study"]["nmr_models"] = 30
    results["partner328"]["example"]["assemblies"] = [{"assembly": str(i)} for i in range(1, 9)]
    monkeypatch.setattr(series, "DIRECTORY", root)
    monkeypatch.setattr(series.verify_partner_example, "run", reader("partner226"))
    monkeypatch.setattr(series.verify_pabpc1_example, "run", reader("partner328"))
    third = SimpleNamespace(run=reader("partner359"))
    monkeypatch.setattr(adhoc, "verify_u1a_example", third, raising=False)

    def stage():
        for name, result in results.items():
            path = root / name / "assessment.json"
            path.write_bytes(series.encoded(result))
            path.chmod(0o600)
    stage()
    return root, results, calls, stage


def test_single_receipt_and_no_writes(workspace, capsys):
    root, results, calls, _ = workspace

    def snapshot():
        return {p: (p.read_bytes(), p.stat().st_ino, p.stat().st_mtime_ns)
                for p in root.rglob("*") if p.is_file()}

    before = snapshot()
    series.main([])
    assert capsys.readouterr().out == "Verified 3 independent private RNA–protein observations.\n"
    assert series.run(root) == 3
    with pytest.raises(SystemExit):
        series.main(["--apply"])
    assert calls == list(results) * 2
    assert snapshot() == before


@pytest.mark.parametrize(("section", "field"), [
    ("study", "pmid"), ("study", "doi"), ("study", "pdb"), ("protein_reference", "accession"),
])
def test_repeated_identity_even_with_different_other_fields(workspace, section, field):
    root, results, _, stage = workspace
    value = results["partner328"]["example"][section][field]
    results["partner359"]["example"][section][field] = value.upper() if field == "doi" else value
    stage()
    with pytest.raises(ValueError, match="Repeated"):
        series.run(root)


@pytest.mark.parametrize(("section", "field", "wrong"), [
    ("study", "pmid", "1234"), ("study", "revision", "0.1"), ("rna", "transcript", "assumed"),
    ("rna", "label_span", [True, 4]), ("rna", "taxon", "assumed"), ("rna", "sequence_sha256", ""),
    ("assayed_protein", "assayed_isoform", "assumed"), ("assayed_protein", "matched_residues", 6),
    ("assayed_protein", "matched_residues", 5), ("assayed_protein", "differences", []),
    ("assayed_protein", "reference_span", [59, 63]), ("assayed_protein", "label_span", [1, 4]),
    ("protein_reference", "sequence_version", True), ("source_sha256", "paper", "unknown"),
])
def test_invalid_fresh_and_saved_pair(workspace, section, field, wrong):
    root, results, _, stage = workspace
    results["partner359"]["example"][section][field] = wrong
    stage()
    with pytest.raises(ValueError):
        series.run(root)


def test_preference_cannot_count_as_pair(workspace):
    root, results, _, stage = workspace
    results["partner226"]["negative_control"]["pair_supported"] = True
    stage()
    with pytest.raises(ValueError, match="preference"):
        series.run(root)


@pytest.mark.parametrize("name", ["partner226", "partner328", "partner359"])
def test_missing_swapped_or_changed_assessment(workspace, name):
    root, results, _, _ = workspace
    path = root / name / "assessment.json"
    path.unlink()
    with pytest.raises(FileNotFoundError):
        series.run(root)
    other = next(key for key in results if key != name)
    for payload in (series.encoded(results[other]), series.encoded(results[name]) + b"\n"):
        path.write_bytes(payload)
        path.chmod(0o600)
        with pytest.raises(ValueError, match="fresh replay"):
            series.run(root)
        assert path.read_bytes() == payload


def test_assessment_must_be_private(workspace):
    root, _, _, _ = workspace
    path = root / "partner359" / "assessment.json"
    path.chmod(0o644)
    with pytest.raises(ValueError, match="private regular"):
        series.run(root)
    path.unlink()
    path.symlink_to(root / "partner328" / "assessment.json")
    with pytest.raises(ValueError, match="private regular"):
        series.run(root)
