"""Check the #359 and #362 read-only series receipt using synthetic replay data, 2026-12-31 UTC."""

import hashlib
import json
from copy import deepcopy

import pytest

from scripts.adhoc import verify_partner_series as series


def domain(description, first, last):
    return {"type": "Domain", "description": description, "location": {
        "start": {"value": first, "modifier": "EXACT"}, "end": {"value": last, "modifier": "EXACT"},
    }}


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

    for name, (_, version, revision, (pmid, doi, pdb, accession)) in series.STUDIES.items():
        (root / name).mkdir(mode=0o700)
        identifier = accession.removeprefix("UniProtKB:")
        filename = identifier + ".json"
        if name == "partner362":
            # Exercise the pinned KH interval even when the individual reader is stubbed.
            feature = domain("KH 3", 406, 473)
        else:
            monkeypatch.setitem(series.DOMAINS, accession, [("RRM", 11, 13)])
            feature = domain("RRM", 11, 13)
        entry = {"primaryAccession": identifier, "features": [
            feature, domain("Other", 15, 19), {"type": "Region"},
        ]}
        source = root / name / filename
        source.write_bytes(json.dumps(entry).encode())
        source.chmod(0o600)
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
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
            "source_sha256": {filename: digest, "deposit": "5" * 64, "paper": "6" * 64},
        }
        results[name] = {"format_version": version, "example": example}
    results["partner359"]["example"]["assayed_protein"]["differences"] = [
        {"label_position": 3}, {"label_position": 5}
    ]
    nova = results["partner362"]["example"]
    nova["protein_reference"].update(length=492, entry_version=174, release="2026_04")
    nova["assayed_protein"].update(label_span=[2, 87], reference_span=[406, 491], matched_residues=86)
    nova["assemblies"] = [{"assembly": "1"}, {"assembly": "2"}]
    results["partner226"]["negative_control"] = {"pair_supported": False}
    results["partner226"]["example"]["study"]["nmr_models"] = 30
    results["partner328"]["example"]["assemblies"] = [{"assembly": str(i)} for i in range(1, 9)]
    monkeypatch.setattr(series, "DIRECTORY", root)
    monkeypatch.setattr(series.verify_partner_example, "run", reader("partner226"))
    monkeypatch.setattr(series.verify_pabpc1_example, "run", reader("partner328"))
    monkeypatch.setattr(series.verify_u1a_example, "run", reader("partner359"))
    monkeypatch.setattr(series.verify_nova2_example, "run", reader("partner362"))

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
    assert capsys.readouterr().out == "Verified 4 independent private RNA–protein observations.\n"
    assert series.run(root) == 4
    with pytest.raises(SystemExit):
        series.main(["--apply"])
    assert calls == list(results) * 2
    assert snapshot() == before


@pytest.mark.parametrize("name", ["partner359", "partner362"])
@pytest.mark.parametrize(("section", "field"), [
    ("study", "pmid"), ("study", "doi"), ("study", "pdb"), ("protein_reference", "accession"),
])
def test_repeated_identity_even_with_different_other_fields(workspace, name, section, field):
    root, results, _, stage = workspace
    value = results["partner328"]["example"][section][field]
    results[name]["example"][section][field] = value.upper() if field == "doi" else value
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


@pytest.mark.parametrize("name", list(series.STUDIES))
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


@pytest.mark.parametrize("change", [
    "missing", "wrong_name", "shifted", "uncertain", "boundary", "duplicate", "swapped", "digest",
])
def test_domain_annotations(workspace, change):
    root, results, _, stage = workspace
    path = root / "partner359" / "P09012.json"
    entry = json.loads(path.read_bytes())
    features = entry["features"]
    if change == "missing":
        features.pop(0)
    elif change == "wrong_name":
        features[0]["description"] = "Different"
    elif change == "shifted":
        features[0]["location"]["start"]["value"] = 12
    elif change == "uncertain":
        features[0]["location"]["end"]["modifier"] = "OUTSIDE"
    elif change == "boundary":
        # An additional domain beginning at the last aligned residue overlaps.
        features[1]["location"]["start"]["value"] = 14
    elif change == "duplicate":
        features.append(features[0])
    elif change == "swapped":
        entry["primaryAccession"] = "Q9NWB1"
    path.write_bytes(json.dumps(entry, indent=1).encode())
    if change != "digest":
        hashes = results["partner359"]["example"]["source_sha256"]
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        stage()
    with pytest.raises(ValueError, match="domain|SHA-256"):
        series.run(root)


@pytest.mark.parametrize("change", ["swapped", "rrm", "extra_domain", "disjoint", "shifted"])
def test_nova2_domain_must_match_the_reference(workspace, change):
    root, results, _, stage = workspace
    example = results["partner362"]["example"]
    path = root / "partner362" / "Q9UNW9.json"
    entry = json.loads(path.read_bytes())
    if change == "swapped":
        entry = json.loads((root / "partner359" / "P09012.json").read_bytes())
    elif change == "rrm":
        entry["features"][0]["description"] = "RRM"
    elif change == "extra_domain":
        entry["features"].append(domain("RRM", 475, 487))
    elif change == "disjoint":
        example["assayed_protein"]["reference_span"] = [90, 175]
    else:
        entry["features"][0]["location"]["start"]["value"] += 1
    path.write_bytes(json.dumps(entry).encode())
    example["source_sha256"][path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    stage()
    reason = "Wrong UniProtKB entry" if change == "swapped" else "Reassess domains overlapping"
    with pytest.raises(ValueError, match=reason):
        series.run(root)
