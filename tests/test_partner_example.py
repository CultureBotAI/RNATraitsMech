"""Synthetic assessment inputs and private file checks for #226, 2026-12-29 UTC."""

import hashlib
import json
from copy import deepcopy

import pytest

from scripts.adhoc import verify_partner_example as pilot


def digest(value):
    return hashlib.sha256((json.dumps(value, indent=2, sort_keys=True) + "\n").encode()).hexdigest()


@pytest.fixture
def records(tmp_path, monkeypatch):
    folder = tmp_path / "private"
    folder.mkdir(mode=0o700)
    reference = {
        "accession": "UniProtKB:Q9NWB1", "displayed": "Q9NWB1-1", "entry_version": 200,
        "release": "2026_04", "sequence_version": 2, "sequence_sha256": "1" * 64,
        "length": 397, "taxon": "NCBITaxon:9606",
    }
    pair = {
        "study": {"pdb": "2ERR", "revision": "1.4", "nmr_models": 30, "pmid": "16362037", "doi": "test"},
        "rna": {"entity": "1", "author_chain": "B", "label_chain": "A", "label_span": [1, 7],
                "author_span": [197, 203], "sequence_sha256": "2" * 64, "synthetic": True,
                "transcript": None},
        "protein": {"entity": "2", "author_chain": "A", "label_chain": "B", "author_span": [109, 196],
                    "label_span": [22, 109], "excluded_tag_label_span": [1, 21], "matched_residues": 88,
                    "reference_span": [109, 196], "segment_sha256": "3" * 64, "assayed_isoform": None},
        "reference": reference, "coordinates": "one-based inclusive", "observation": "synthetic test",
        "source_sha256": {"entry": "4" * 64, "structure": "5" * 64, "article": "6" * 64},
    }
    control = {
        "study": {"primary_pmids": ["23846655"], "assay": "RNAcompete",
                  "evidence_scope": "in vitro preference",
                  "transcript_binding": "unresolved", "sha256": {"archive": "7" * 64, "report": "8" * 64}},
        "material": {"experiment": "RNCMPT00168", "insert_sha256": "9" * 64},
        "reference": {
            **reference, "reference_span": [69, 237], "coordinates": "one-based inclusive",
            "matched_residues": 169, "alternative_change_spans": {"other": [[1, 9]]},
            "alternative_change_overlaps_span": {"other": False},
        },
        "source_sha256": {"entry": "4" * 64, "workbook": "a" * 64},
    }
    path = folder / "candidate.json"
    path.write_text(json.dumps(pair))
    path.chmod(0o600)

    # The two source suites exercise the raw formats. Stub their verified returns here.
    def reader(data):
        def run(directory, *, apply):
            assert directory == folder and apply is False
            return deepcopy(data)
        return run

    monkeypatch.setattr(pilot, "DIRECTORY", folder)
    monkeypatch.setattr(pilot.structure, "run", reader(pair))
    monkeypatch.setattr(pilot.preference, "run", reader(control))
    monkeypatch.setattr(pilot, "STRUCTURE_SHA256", digest(pair))
    monkeypatch.setattr(pilot, "PREFERENCE_SHA256", digest(control))
    return folder, pair, control


def test_one_pair_and_one_excluded_control(records, capsys):
    folder, pair, control = records
    path = folder / "assessment.json"
    pilot.main([])
    preview = capsys.readouterr().out
    assert not path.exists()
    assert json.loads(preview) == {
        "format_version": 1,
        "example": {
            "study": {**pair["study"], "method": "SOLUTION NMR"}, "observation": pair["observation"],
            "coordinates": pair["coordinates"], "rna": {**pair["rna"], "taxon": None},
            "assayed_protein": pair["protein"], "protein_reference": pair["reference"],
            "source_sha256": pair["source_sha256"], "assessment_sha256": digest(pair),
        },
        "negative_control": {
            "assay": "RNAcompete", "experiment": "RNCMPT00168", "pmid": "23846655",
            "scope": "in vitro preference", "insert_sha256": "9" * 64,
            "displayed": "Q9NWB1-1", "sequence_version": 2,
            "coordinates": "one-based inclusive", "reference_span": [69, 237],
            "source_sha256": {"entry": "4" * 64, "workbook": "a" * 64, "archive": "7" * 64,
                              "report": "8" * 64},
            "assessment_sha256": digest(control), "pair_supported": False,
            "reason": "no individual RNA identified", "transcript_binding": "unresolved",
        },
    }
    pilot.main(["--apply"])
    inode = path.stat().st_ino
    pilot.main(["--apply"])
    assert path.read_text() == preview
    assert path.stat().st_ino == inode and path.stat().st_mode & 0o777 == 0o600
    path.write_text("unrelated")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.main(["--apply"])
    assert path.read_text() == "unrelated"


@pytest.mark.parametrize(("section", "field", "wrong"), [
    ("study", "pdb", "other"), ("study", "revision", "1.3"), ("study", "pmid", "23846655"),
    ("study", "doi", "wrong"), ("study", "nmr_models", 1), ("study", "method", "inferred"),
    ("rna", "entity", "2"), ("rna", "label_chain", "B"), ("rna", "author_chain", "A"),
    ("rna", "label_span", [197, 203]), ("rna", "sequence_sha256", "3" * 64),
    ("rna", "synthetic", 1), ("rna", "transcript", "assigned"), ("rna", "taxon", "NCBITaxon:9606"),
    ("protein", "author_chain", "B"), ("protein", "label_chain", "A"),
    ("protein", "reference_span", [69, 237]), ("protein", "label_span", [1, 109]),
    ("protein", "excluded_tag_label_span", [1, 20]), ("protein", "assayed_isoform", "Q9NWB1-1"),
    ("protein", "segment_sha256", "9" * 64), ("reference", "displayed", "Q9NWB1-3"),
    ("reference", "entry_version", 201), ("reference", "sequence_version", 2.0),
    ("reference", "release", "new"), ("reference", "sequence_sha256", "3" * 64),
    ("reference", "accession", "other"), ("source_sha256", "article", "7" * 64),
])
def test_reject_changed_candidate(records, section, field, wrong):
    folder, pair, _ = records
    candidate = deepcopy(pair)
    candidate[section][field] = wrong
    (folder / "candidate.json").write_text(json.dumps(candidate))
    with pytest.raises(ValueError, match="differs"):
        pilot.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


def test_control_cannot_substitute_for_either_side(records):
    folder, pair, control = records
    with pytest.raises(pilot.MissingRNA):
        pilot.validate_pair(pair, control)
    (folder / "candidate.json").write_text(json.dumps(control))
    with pytest.raises(ValueError, match="differs"):
        pilot.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


@pytest.mark.parametrize("change", ["control", "both", "reference", "rna"])
def test_corrupt_or_inapplicable_control_is_not_a_successful_rejection(records, monkeypatch, change):
    folder, pair, control = records
    if change == "control":
        control["study"]["sha256"]["archive"] = "changed"
    elif change == "both":
        pair["study"]["pmid"] = "23846655"
        (folder / "candidate.json").write_text(json.dumps(pair))
    elif change == "reference":
        control["reference"]["release"] = "different"
        monkeypatch.setattr(pilot, "PREFERENCE_SHA256", digest(control))
    else:
        control["rna"] = pair["rna"]
        monkeypatch.setattr(pilot, "PREFERENCE_SHA256", digest(control))
    with pytest.raises(ValueError, match="reviewed snapshot|versioned protein"):
        pilot.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


@pytest.mark.parametrize(("section", "field", "value"), [
    ("study", "method", "different"), ("rna", "taxon", "NCBITaxon:9606"),
    ("rna", "synthetic", False), ("rna", "synthetic", 1),
])
def test_new_source_qualifiers_require_review(records, monkeypatch, section, field, value):
    folder, pair, _ = records
    pair[section][field] = value
    monkeypatch.setattr(pilot, "STRUCTURE_SHA256", digest(pair))
    (folder / "candidate.json").write_text(json.dumps(pair))
    with pytest.raises(ValueError, match="method and RNA origin"):
        pilot.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


@pytest.mark.parametrize("change", [
    lambda ref: ref.update(isoform="other"),
    lambda ref: ref.pop("sequence_version"),
    lambda ref: ref.pop("reference_span"),
    lambda ref: ref.pop("alternative_change_spans"),
    lambda ref: ref.update(coordinates="zero-based"),
])
def test_reference_shape_and_coordinates(records, monkeypatch, change):
    folder, _, control = records
    change(control["reference"])
    monkeypatch.setattr(pilot, "PREFERENCE_SHA256", digest(control))
    with pytest.raises(ValueError, match="versioned protein reference"):
        pilot.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


@pytest.mark.parametrize(("pair_frame", "control_frame"), [
    (1, True), (True, 1), ("zero-based", "zero-based"),
    ("zero-based", "one-based inclusive"), ("one-based inclusive", "zero-based"),
])
def test_requalified_frames_require_the_documented_convention(
    records, monkeypatch, pair_frame, control_frame
):
    folder, pair, control = records
    pair["coordinates"] = pair_frame
    control["reference"]["coordinates"] = control_frame
    monkeypatch.setattr(pilot, "STRUCTURE_SHA256", digest(pair))
    monkeypatch.setattr(pilot, "PREFERENCE_SHA256", digest(control))
    (folder / "candidate.json").write_text(json.dumps(pair))
    with pytest.raises(ValueError, match="versioned protein reference"):
        pilot.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


def test_missing_input_failure_propagates(records, monkeypatch):
    folder, _, _ = records

    def fail(directory, *, apply):
        raise FileNotFoundError

    monkeypatch.setattr(pilot.preference, "run", fail)
    with pytest.raises(FileNotFoundError):
        pilot.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


def test_no_duplicate_keys_or_extra_fields(records):
    folder, pair, _ = records
    path = folder / "candidate.json"
    path.write_text(json.dumps(pair).replace('"entity": "1"', '"entity": "2", "entity": "1"'))
    with pytest.raises(ValueError, match="Repeated"):
        pilot.run(folder, apply=True)
    path.write_text(json.dumps({**pair, "extra": "do not publish"}))
    with pytest.raises(ValueError, match="differs"):
        pilot.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


@pytest.mark.parametrize("filename", ["candidate.json", "assessment.json"])
def test_refuse_redirected_files(records, filename):
    folder, _, _ = records
    path = folder / filename
    path.unlink(missing_ok=True)
    path.symlink_to(folder / "missing")
    with pytest.raises(ValueError, match="private regular file"):
        pilot.run(folder, apply=True)
    assert not (folder / "missing").exists()


def test_no_partial_flag_or_public_directory(records):
    folder, _, _ = records
    with pytest.raises(SystemExit):
        pilot.main(["--app"])
    folder.chmod(0o755)
    with pytest.raises(ValueError, match="private staging"):
        pilot.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()
