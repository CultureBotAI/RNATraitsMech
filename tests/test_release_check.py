"""Local release checks for issue #4. All test artifacts use synthetic content."""

import json
import subprocess
from unittest.mock import patch
from zipfile import ZipFile

import pytest

from rnatraitsmech import croissant, validate
from scripts.adhoc import check_release as release


def test_revision_and_private_inputs(tmp_path):
    def git(*args):
        subprocess.run(["git", *args], cwd=tmp_path, check=True, capture_output=True)

    git("init", "-q", "--initial-branch=fixture")
    git("-c", "user.name=Test", "-c", "user.email=test@example.invalid",
        "-c", "commit.gpgsign=false", "commit", "--allow-empty", "-m", "fixture")
    head = release.git(tmp_path, "rev-parse", "HEAD")
    release.check_checkout(tmp_path, head)
    with pytest.raises(ValueError, match="revision"):
        release.check_checkout(tmp_path, "0" * 40)
    cache = tmp_path / "references_cache"
    cache.mkdir()
    (cache / "source.md").write_text("synthetic fixture")
    git("add", "-f", "references_cache/source.md")
    with pytest.raises(ValueError, match="Dirty checkout"):
        release.check_checkout(tmp_path, head)
    with pytest.raises(ValueError, match="Private input"):
        release.check_inputs(tmp_path)


def test_registry_credits_the_bound_vocabularies():
    entry = croissant.registry_entry()
    sources = croissant.registry_sources(entry)
    used = {item["prov:label"]: item for item in sources["prov:used"]}
    assert used["Gene Ontology"]["@id"] == "https://geneontology.org/"
    assert "Gene Ontology Consortium" in used["Gene Ontology"]["description"]
    assert used["Sequence Ontology"]["@id"] == "https://www.sequenceontology.org/"
    assert "Rfam" in used
    primary = {item["prov:label"] for item in sources["prov:hadPrimarySource"]}
    assert "PubMed" in primary
    assert not primary.intersection({"Gene Ontology", "Sequence Ontology"})


def test_registry_matches_record_bindings():
    records = {path: validate.load(path) for path in validate.iter_records()}
    release.check_ontologies(croissant.registry_entry(), records)


def test_registry_uses_only_bound_descriptor_prefixes(example):
    record = next(iter(example.values()))
    record.update({
        "description_evidence": [{"reference": "PMID:123"}],
        "mappings": [{"object_id": "Rfam:RM00029"}],
        "sequence_features": [{"preferred_term": "unbound"}, {"term": {"id": "SO:0000714"}}],
    })
    release.check_ontologies({"ontologies": ["SO"]}, example)
    record["molecular_functions"] = [{"term": {"id": "GO:0004526"}}]
    release.check_ontologies({"ontologies": ["SO", "GO"]}, example)
    release.check_ontologies({"ontologies": ["GO", "SO"]}, example)
    for declared in (["SO"], ["GO"], ["SO", "GO", "PMID"], ["SO", "GO", "SO"], [], None):
        with pytest.raises(ValueError, match="ontology"):
            release.check_ontologies({"ontologies": declared}, example)


def test_registry_drift():
    entry = croissant.registry_entry()
    count = entry["record_count"]
    release.check_registry(entry, count)
    with pytest.raises(ValueError, match="record count"):
        release.check_registry(entry, count + 1)
    entry["record_count_source"]["pattern"] = "**/*.yaml"
    with pytest.raises(ValueError, match="record selection"):
        release.check_registry(entry, count)
    entry["record_count_source"]["pattern"] = "*.yaml"
    entry["products"][0]["product_url"] += "/missing"
    with pytest.raises(ValueError, match="products"):
        release.check_registry(entry, count)


@pytest.mark.parametrize("field", ["license", "code_license"])
@pytest.mark.parametrize("key", ["id", "label", "spdx_id"])
def test_registry_license_fields(field, key):
    entry = croissant.registry_entry()
    entry[field][key] = "https://opensource.org/license/mit" if key == "id" else "MIT"
    with pytest.raises(ValueError, match="license differs"):
        release.check_registry(entry, entry["record_count"])


def test_registry_product_license():
    entry = croissant.registry_entry()
    entry["products"][0]["license"] = entry["code_license"]
    with pytest.raises(ValueError, match="product license"):
        release.check_registry(entry, entry["record_count"])


@pytest.mark.parametrize("name", [
    "build", "build/export", "build/doc-examples", "docs", "site", "docs/records",
    "docs/structure.md", "docs/corpus.md", "docs/downloads.md", ".mkdocs.site.yml",
])
def test_rebuild_rejects_redirected_output_before_qc(tmp_path, name):
    checkout = tmp_path / "candidate"
    destination = checkout / name
    destination.parent.mkdir(parents=True)
    shared = tmp_path / "shared"
    shared.mkdir()
    keep = shared / "original.txt"
    keep.write_text("retain me")
    directory = not destination.suffix
    destination.symlink_to(shared if directory else keep, target_is_directory=directory)
    with patch.object(release.subprocess, "run") as run:
        with pytest.raises(ValueError, match="Symlink"):
            release.rebuild(checkout)
        run.assert_not_called()
    assert keep.read_text() == "retain me"


@pytest.fixture
def example(tmp_path):
    path = tmp_path / "data/traits/control.yaml"
    path.parent.mkdir(parents=True)
    record = {"name": "Control", "status": "PROPOSED", "id": "fixture"}
    path.write_text(json.dumps(record))
    return {path: record}


def test_record_pages(tmp_path, example):
    browser = tmp_path / "records"
    (browser / "records").mkdir(parents=True)
    index = browser / "index.html"
    index.write_text('<a href="records/control.html">Control</a>')
    card = browser / "records/control.html"
    page = '<h1>Control</h1><span class="id">fixture</span><span class="badge status">proposed</span>'
    card.write_text(page)
    release.check_pages(tmp_path, example)
    badge = '<details><span class="badge access">abstract only</span></details>'
    card.write_text(page + badge)
    with pytest.raises(ValueError, match="Private cache metadata"):
        release.check_pages(tmp_path, example)
    card.write_text(page)
    original = index.read_text()
    index.write_text(original + badge)
    with pytest.raises(ValueError, match="Private cache metadata"):
        release.check_pages(tmp_path, example)
    index.write_text(original)
    for old in ("Control", "fixture", "proposed"):
        card.write_text(page.replace(old, "wrong"))
        with pytest.raises(ValueError, match="differs"):
            release.check_pages(tmp_path, example)
    card.write_text(page)
    index.write_text("")
    with pytest.raises(ValueError, match="index"):
        release.check_pages(tmp_path, example)


def test_index_swapped_links(tmp_path, example):
    second = tmp_path / "data/traits/second.yaml"
    example[second] = {"name": "Second", "id": "other", "status": "PROPOSED"}
    browser = tmp_path / "records"
    browser.mkdir()
    (browser / "index.html").write_text(
        '<a href="records/second.html">Control</a><a href="records/control.html">Second</a>'
    )
    with pytest.raises(ValueError, match="index names"):
        release.check_pages(tmp_path, example)


def test_downloads(tmp_path, example):
    out = tmp_path / "build/export"
    out.mkdir(parents=True)
    page = tmp_path / "site/downloads/index.html"
    page.parent.mkdir(parents=True)
    archive = out / "rnatraitsmech-records.zip"
    payload = out / "rnatraitsmech-records.json"
    files = {archive.name, payload.name}
    rows = "".join(f"<tr><td><code>{name}</code></td></tr>" for name in files)
    page.write_text(f"<table><tbody>{rows}</tbody></table>")
    payload.write_text(json.dumps(list(example.values())))
    with ZipFile(archive, "w") as zf:
        zf.write(next(iter(example)), "traits/control.yaml")
    release.check_exports(tmp_path, example, files)
    payload.write_text("[]")
    with pytest.raises(ValueError, match="JSON differs"):
        release.check_exports(tmp_path, example, files)
    with ZipFile(archive, "w") as zf:
        zf.writestr("traits/control.yaml", "changed")
    with pytest.raises(ValueError, match="Changed YAML"):
        release.check_exports(tmp_path, example, files)
    payload.unlink()
    with pytest.raises(ValueError, match="missing export"):
        release.check_exports(tmp_path, example, files)
    page.write_text("")
    with pytest.raises(ValueError, match="Downloads page"):
        release.check_exports(tmp_path, example, files)
