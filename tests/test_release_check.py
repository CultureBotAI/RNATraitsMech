"""Local release checks for issue #4. All test artifacts use synthetic content."""

import json
import subprocess
from zipfile import ZipFile

import pytest

from rnatraitsmech import croissant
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
    entry["license"]["spdx_id"] = "CC0-1.0"
    with pytest.raises(ValueError, match="license"):
        release.check_registry(entry, count)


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
