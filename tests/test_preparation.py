"""Offline constraints for the proposed coordinator identity and test-only lead (#1)."""

import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from rnatraitsmech.paths import RECORDS_DIR, REPO_ROOT
from rnatraitsmech.validate import load, schema_errors
from scripts.adhoc import verify_preparation as prep
from scripts.adhoc import verify_protein_lead as lead
from scripts.adhoc.verify_preparation import read_proposal

PROPOSALS = REPO_ROOT / "registry/preparation"
# Minimal projection of the pinned record. The explicit Git check reads the
# complete blob. No sibling checkout or network required for the offline gate.
TARGET = {"identifier": "GO:0035613",
          "synonyms": [{"synonym_text": "RNA hairpin binding", "synonym_type": "EXACT_SYNONYM"}]}


def names_digest(mapping):
    """Hash the reviewed set of keys without copying the coordinator's catalogue."""
    return hashlib.sha256("".join(name + "\n" for name in sorted(mapping)).encode()).hexdigest()


@pytest.mark.parametrize("key", ["version", "schema_version"])
@pytest.mark.parametrize("bad", [True, 1.0, "1", None, 2])
def test_version_must_be_integer_one(tmp_path, key, bad):
    path = tmp_path / "proposal.json"
    path.write_text(json.dumps({key: bad}))
    with pytest.raises(ValueError, match="expected integer"):
        read_proposal(path, key)


@pytest.mark.parametrize("key", ["version", "schema_version"])
def test_repeated_decision_rejected_before_registry_merge(tmp_path, key):
    path = tmp_path / "proposal.json"
    path.write_text('{"' + key + '":1,"decisions":{"writer_audit":{},"writer_audit":{}}}')
    with pytest.raises(ValueError, match="duplicate JSON key writer_audit"):
        read_proposal(path, key)


@pytest.mark.parametrize("key", ["version", "schema_version"])
@pytest.mark.parametrize("encoding", ["utf-8-sig", "utf-16"])
def test_proposals_require_plain_utf8(tmp_path, key, encoding):
    path = tmp_path / "proposal.json"
    path.write_bytes(json.dumps({key: 1}).encode(encoding))
    with pytest.raises((json.JSONDecodeError, UnicodeDecodeError)):
        read_proposal(path, key)


def test_preparation_requires_pin_in_selected_tree(tmp_path, monkeypatch):
    monkeypatch.setenv("RNATRAITSMECH_ROOT", str(tmp_path))
    with pytest.raises(FileNotFoundError) as error:
        prep.main()
    assert Path(error.value.filename) == tmp_path.resolve() / "scripts/.vendored_canon_ref"


def test_only_absent_artifacts_may_be_pending(tmp_path):
    name = "scripts/check_vendored_sync.py"
    local = tmp_path / name
    assert not prep.check_artifact(tmp_path, "pilot", set(), name, "unused")
    local.parent.mkdir()
    local.write_text("unreviewed")
    with pytest.raises(ValueError, match="Unexpected local governed artifact"):
        prep.check_artifact(tmp_path, "pilot", set(), name, "unused")
    local.unlink()
    local.symlink_to("missing")
    with pytest.raises(ValueError, match="Unexpected local governed artifact"):
        prep.check_artifact(tmp_path, "pilot", set(), name, "unused")


def test_preparation_is_inert_and_targets_this_repository():
    registry = read_proposal(PROPOSALS / "candidates.json", "version")
    assert set(registry["candidates"]) == {"rnatraitsmech"}
    entry = registry["candidates"]["rnatraitsmech"]
    assert entry["state"] == "preparation"
    assert entry["repository_id"] == 1511142660
    assert entry["github"] == "CultureBotAI/RNATraitsMech"
    assert entry["bootstrap_main_ref"] == "873e12a32849eeae15c01238328cab8fa481c2bb"
    assert entry["environment_variable"] == "RNATRAITSMECH_ROOT"
    assert entry["package_path"] == "src/rnatraitsmech"
    assert entry["schema_paths"] == ["src/rnatraitsmech/schema/rnatraitsmech.yaml"]
    assert (REPO_ROOT / entry["schema_paths"][0]).is_file()
    assert entry["record_globs"] == ["data/traits/*.yaml"]
    caps = entry["capabilities"]
    assert names_digest(caps) == "4a4f5dbb24cc5148938ee92df22a7db54618ba6392d2a31686cfb36e1827d5d6"
    for item in caps.values():
        assert item["status"] in {"disabled", "not_applicable"} and item["reason"].strip()
    for name in ("kgx_export", "sssom_export"):
        assert caps[name]["status"] == "disabled"


def test_proposed_template_defers_installation_and_names_native_evidence():
    config = read_proposal(PROPOSALS / "mech-template.json", "schema_version")
    assert "native_identity" not in config and config["repository"] == "rnatraitsmech"
    assert config["source_ref"] == (REPO_ROOT / "scripts/.vendored_canon_ref").read_text().strip()
    assert config["native_checks"] == [["just", "qc"], ["just", "qc-full"]]
    components = config["components"]
    assert names_digest(components) == "001a3b96e661a4342867ecb700e9cd41f32f2d0035d82c1ca222a2c1e4c5ba3c"
    paths = set(config["extensions"])
    for item in components.values():
        assert item["action"] in {"defer", "not_applicable"} and item["reason"].strip()
        assert item["evidence"]
        paths.update(item["evidence"])
    for path in paths:
        assert (REPO_ROOT / path).exists() and (REPO_ROOT / path).resolve().is_relative_to(REPO_ROOT)


def test_lead_is_only_a_navigation_fixture():
    fixture = load(lead.LEAD)
    lead.check_lead(fixture, TARGET)
    assert not schema_errors(fixture["link"], "CrossCorpusLink")
    source = load(RECORDS_DIR / "rna_tetraloop.yaml")
    assert schema_errors({**source, "cross_corpus_links": [fixture["link"]]})


@pytest.mark.parametrize(("field", "value"), [
    ("source_version", None), ("source_version", "main"), ("source_version", "a" * 40),
    ("corpus", "OtherMech"), ("identifier", "GO:0003723"),
    ("relation", "BINDS"), ("basis", "SAME_IDENTIFIER"), ("extra", True),
])
def test_changed_or_missing_link_fields_fail(field, value):
    fixture = load(lead.LEAD)
    if value is None:
        del fixture["link"][field]
    else:
        fixture["link"][field] = value
    with pytest.raises(ValueError):
        lead.check_lead(fixture, TARGET)


def test_missing_source_target_or_terminology_fails():
    fixture = load(lead.LEAD)
    with pytest.raises(ValueError, match="RNA source"):
        lead.check_lead({**fixture, "source_id": "unknown"}, TARGET)
    with pytest.raises(ValueError, match="missing target"):
        lead.check_lead(fixture, {})
    with pytest.raises(ValueError, match="terminology"):
        lead.check_lead(fixture, {**TARGET, "synonyms": []})


def test_git_object_must_exist_and_match_the_reviewed_bytes(tmp_path, monkeypatch):
    with pytest.raises(ValueError, match="missing ProteinTraitsMech"):
        lead.pinned_target(tmp_path / "missing")
    def wrong_blob(args, *, env, **kwargs):
        assert "GIT_DIR" not in env and "GIT_WORK_TREE" not in env
        assert env["GIT_NO_LAZY_FETCH"] == "1" and "--no-replace-objects" in args
        return SimpleNamespace(returncode=0, stdout=b"{}")

    monkeypatch.setenv("GIT_DIR", "/other/.git")
    monkeypatch.setenv("GIT_WORK_TREE", "/other")
    monkeypatch.setattr(lead.subprocess, "run", wrong_blob)
    with pytest.raises(ValueError, match="target bytes"):
        lead.pinned_target(tmp_path)
