"""Run QC recipes on isolated records and caches for #12 and #15, 2026-12-25.

Stub remote lookups and check the real validators' exit status and diagnostics.
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from rnatraitsmech import qc
from rnatraitsmech.paths import REPO_ROOT

RECORD = Path("data/traits/with spaces/example_rna_trait.yaml")


@pytest.fixture
def checkout(tmp_path, monkeypatch):
    shutil.copy(REPO_ROOT / "justfile", tmp_path)
    shutil.copy(REPO_ROOT / ".linkml-reference-validator.yaml", tmp_path)
    shutil.copytree(REPO_ROOT / "conf", tmp_path / "conf")
    (tmp_path / "src").symlink_to(REPO_ROOT / "src", target_is_directory=True)
    (tmp_path / RECORD).parent.mkdir(parents=True)
    shutil.copy(REPO_ROOT / "tests/data/example_record.yaml", tmp_path / RECORD)
    monkeypatch.setenv("RNATRAITSMECH_ROOT", str(tmp_path))
    monkeypatch.setenv("PYTHONPATH", str(tmp_path / "src"))
    monkeypatch.setenv("PATH", os.pathsep.join([str(tmp_path), str(Path(sys.executable).parent),
                                               os.environ["PATH"]]))
    # Stub only network commands. Never let a missing --offline contact a service.
    uv = tmp_path / "uv"
    uv.write_text("""#!/bin/sh
set -eu
shift  # run
case "$*" in
  "linkml-reference-validator validate data "*)
    if [ -n "${FETCH_ERROR:-}" ]; then echo "fetch failed"; exit 1; fi
    mkdir -p references_cache
    printf '%s\\n' '---' 'title: A Synthetic Source Title' '---' > references_cache/PMID_1.md ;;
  "python -m rnatraitsmech.validate "*|"python -m rnatraitsmech.termcheck "*" --offline") exec "$@" ;;
  "python -m rnatraitsmech.termcheck "*|"python -m rnatraitsmech.terms "*) exit 0 ;;
  *) exit 64 ;;
esac
""")
    uv.chmod(0o755)
    return tmp_path


def run_recipe(checkout, *args):
    return subprocess.run(["just", *args], cwd=checkout, text=True, capture_output=True)


@pytest.mark.parametrize("recipe", ["validate", "validate-changed", "validate-references-all"])
def test_first_fetch_checks_titles_and_title_only_snippets(checkout, recipe):
    path = checkout / RECORD
    data = yaml.safe_load(path.read_text())
    data["description_evidence"] = [{"reference": "PMID:1", "supports": "SUPPORT",
                                     "reference_title": "Unrelated publication",
                                     "snippet": "A Synthetic Source Title"}]
    path.write_text(yaml.safe_dump(data))
    assert ["just", "validate-references-all"] in [cmd for _, cmd in qc.NETWORK]
    args = [] if recipe == "validate-references-all" else [RECORD]
    result = run_recipe(checkout, recipe, *args)
    assert (checkout / "references_cache/PMID_1.md").is_file(), result.stderr
    assert result.returncode != 0
    assert "reference_title does not match" in result.stdout
    assert "snippet only quotes the title" in result.stdout


def test_failed_fetch_cannot_be_masked_by_successful_local_checks(checkout, monkeypatch):
    monkeypatch.setenv("FETCH_ERROR", "1")
    result = run_recipe(checkout, "validate-changed", RECORD)
    assert result.returncode != 0 and "fetch failed" in result.stdout


def test_offline_gate_requires_cached_bindings_even_for_nested_records(checkout):
    recipe = "validate-terms-offline-all"
    assert ["just", recipe] in [cmd for _, cmd in qc.OFFLINE]
    result = run_recipe(checkout, recipe)
    assert result.returncode != 0
    assert "SO:0000110" in result.stdout, result.stdout + result.stderr
