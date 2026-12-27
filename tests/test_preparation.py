"""Offline constraints for the X-Mech preparation and test-only lead (#1)."""

import hashlib
import json
import tomllib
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


def test_canonical_files_come_only_from_the_pinned_commit(monkeypatch):
    calls = []
    monkeypatch.setattr(prep, "git", lambda root, *args: calls.append((root, args)) or b"canonical")
    pin = "a" * 40
    fetch = prep.pinned_source(Path("claw"), pin, lambda ref, path: f"https://raw.example/claw/{ref}/{path}")
    assert fetch(f"https://raw.example/claw/{pin}/src/file.py") == b"canonical"
    assert calls == [(Path("claw"), ("show", f"{pin}:src/file.py"))]
    with pytest.raises(ValueError, match="Not a canonical file at the pin"):
        fetch(f"https://raw.example/claw/{'b' * 40}/src/file.py")
    assert len(calls) == 1


def test_pin_must_be_merged_or_sealed(tmp_path):
    def git(*args):
        identity = ["-c", "user.name=test", "-c", "user.email=test", "-c", "commit.gpgsign=false"]
        return prep.git(tmp_path, *identity, *args).decode().strip()

    git("init", "-q")
    git("commit", "-q", "--allow-empty", "-m", "merged")
    merged = git("rev-parse", "HEAD")
    with pytest.raises(ValueError, match="needs a fetch"):
        prep.check_accepted(tmp_path, merged)
    git("update-ref", "refs/remotes/origin/main", merged)
    prep.check_accepted(tmp_path, merged)

    def commit(path, text):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / path).write_text(text)
        git("add", path)
        git("commit", "-q", "-m", path)
        return git("rev-parse", "HEAD")

    admission = commit(f"{prep.CLAW_GOVERNANCE}/vendored_artifacts.json", "{}")
    with pytest.raises(ValueError, match="neither contains nor seals"):
        prep.check_accepted(tmp_path, admission)

    good = {"consumer": {"key": "rnatraitsmech"}, "source_ref": admission,
            "source_manifest_sha256": hashlib.sha256(b"{}").hexdigest()}
    for change, accepted in [({}, True), ({"source_ref": merged}, False),
                             ({"source_manifest_sha256": "0" * 64}, False),
                             ({"consumer": {"key": "dnatraitsmech"}}, False)]:
        git("checkout", "-q", "--detach", merged)  # CLAW's main never contains the admission commit itself
        sealed = commit(prep.DECLARATION, json.dumps(good | change))
        git("update-ref", "refs/remotes/origin/main", sealed)
        if accepted:
            prep.check_accepted(tmp_path, admission)
        else:
            with pytest.raises(ValueError, match="another commit or manifest"):
                prep.check_accepted(tmp_path, admission)


def test_fleet_entry_must_name_existing_files(tmp_path):
    mech = SimpleNamespace(schema_paths=["src/rnatraitsmech/schema/rnatraitsmech.yaml"],
                           record_globs=["data/traits/*.yaml"])
    prep.check_native_paths(REPO_ROOT, mech)
    with pytest.raises(ValueError, match="missing schema"):
        prep.check_native_paths(tmp_path, mech)
    mech.record_globs = ["data/none/*.yaml"]
    with pytest.raises(ValueError, match="No record matches"):
        prep.check_native_paths(REPO_ROOT, mech)


def test_shared_files_are_exempt_from_local_edits():
    """Lint and Dependabot must leave the byte-checked files alone."""
    lint = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text())["tool"]["ruff"]["extend-exclude"]
    shared = {"scripts/auto_merge_ready_prs.py", "scripts/check_vendored_sync.py", "scripts/chem_formula.py",
              "scripts/deep_research_contract.py", "scripts/record_review.py",
              "scripts/validate_id_label_correspondence.py", "scripts/verify_merge_integrity.py",
              "tests/test_curation_timestamp_schema.py", "tests/test_id_label_empty_adapter.py",
              "tests/test_id_label_plausibility.py", "tests/test_id_label_unknown_prefix.py",
              "tests/test_record_review_contract.py", "tests/test_skill_frontmatter.py"}
    assert set(lint) == shared
    updates = load(REPO_ROOT / ".github/dependabot.yml")["updates"]
    skipped = {p for u in updates if u["package-ecosystem"] == "github-actions" for p in u["exclude-paths"]}
    assert skipped == {".github/workflows/merge-queue-admission.yaml", ".github/workflows/pr-shepherd.yml",
                       ".github/workflows/verify-merge-integrity.yaml"}
    for path in shared | skipped:
        assert (REPO_ROOT / path).is_file()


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
