"""Release checks for the Pages catalogue, its evidence boundary and the shared facets."""

import json
from copy import deepcopy
from pathlib import Path

import pytest

from rnatraitsmech import docs, render
from rnatraitsmech.paths import PACKAGE_DIR, PAGES_DIR


def test_only_home_claims_the_public_root():
    pages = render.build(public=True)
    # docs.py writes the intermediate home.html to docs/index.html and
    # copies the remaining files below docs/records/ for the Pages build.
    home = pages[PAGES_DIR / "home.html"]
    catalogue = pages[PAGES_DIR / "index.html"]
    url = "https://culturebotai.github.io/RNATraitsMech/"
    assert home.count('rel="canonical"') == 1
    assert f'<link rel="canonical" href="{url}">' in home
    assert f'<meta property="og:url" content="{url}">' in home
    data = json.loads(home.split('<script type="application/ld+json">', 1)[1].split('</script>', 1)[0])
    assert data["@type"] == "CollectionPage" and data["url"] == url
    assert data["isPartOf"]["@type"] == "WebSite"
    assert data["isPartOf"]["url"] == url
    assert home.count('<meta property="og:type" content="website">') == 1
    assert f'<title>{data["name"]}</title>' in home
    assert f'<meta property="og:title" content="{data["name"]}">' in home
    assert f'<meta name="description" content="{data["description"]}">' in home
    assert f'<meta property="og:description" content="{data["description"]}">' in home
    assert 'rel="canonical"' not in catalogue
    assert 'property="og:' not in catalogue
    assert 'application/ld+json' not in catalogue
    for path, page in pages.items():
        if path.suffix != ".html" or path == PAGES_DIR / "home.html":
            continue
        assert f'rel="canonical" href="{url}"' not in page, path
        assert f'property="og:url" content="{url}"' not in page, path
        for block in page.split('<script type="application/ld+json">')[1:]:
            metadata = json.loads(block.split("</script>", 1)[0])
            assert metadata.get("url") != url, path


def test_public_navigation_and_help_use_reader_labels():
    pages = render.build(public=True)
    for path, page in pages.items():
        if path.suffix == ".html":
            assert '<a href="https://culturebotai.github.io/mechs/">All Mech projects</a>' in page
    assert "Record counts and review status" in pages[PAGES_DIR / "home.html"]
    assert render.help_text("datasets") == "Public datasets relevant to this record."


def test_public_citations_keep_credit_without_source_text_or_review_notes(monkeypatch):
    item = {"reference": "PMID:123", "reference_title": "A credited study",
            "snippet": "VERBATIM SOURCE", "explanation": "The curator explains the scope.",
            "full_text_request": {"reason": "PRIVATE REQUEST"}}
    data = {"name": "RNA <example>", "id": "rnatraitsmech:test", "trait_axis": "STRUCTURE",
            "status": "PROPOSED", "description": "Curated definition", "description_evidence": [item],
            "sequence_features": [{"preferred_term": "loop", "evidence": [item]}],
            "datasets": [{"title": "Example", "url": "https://example.org", "evidence": [item],
                          "files": ["PRIVATE DATA"]}], "curation_history": [{"description": "INTERNAL"}]}
    before = deepcopy(data)
    monkeypatch.setattr(render, "iter_records", lambda: [Path("example.yaml")])
    monkeypatch.setattr(render, "load", lambda _: data)
    monkeypatch.setattr(render, "cached_meta", lambda _: pytest.fail("public build consulted local cache"))
    pages = render.build(public=True)
    assert data == before
    html = pages[PAGES_DIR / "records/example.html"]
    for private in ("VERBATIM SOURCE", "PRIVATE REQUEST", "PRIVATE DATA", "INTERNAL", "<blockquote"):
        assert private not in "".join(pages.values())
    assert "A credited study" in html and "The curator explains the scope." in html
    assert "https://pubmed.ncbi.nlm.nih.gov/123" in html
    for name in ("home.html", "index.html"):
        catalogue = pages[PAGES_DIR / name]
        assert "RNA &lt;example&gt;" in catalogue and "RNA <example>" not in catalogue
        assert 'data-content="+-+"' in catalogue
        assert 'data-content-filter="datasets"' in catalogue


def test_record_wide_citations_are_searchable_and_counted_once(monkeypatch):
    evidence = {"reference": "PMID:123", "snippet": "REVIEW ONLY"}
    other = {**evidence, "reference": "PMID:456", "explanation": "Also relevant."}
    data = {"name": "Loop", "id": "rnatraitsmech:test", "trait_axis": "STRUCTURE",
            "status": "PROPOSED", "description": "Curated definition",
            "description_evidence": [evidence], "evidence": [evidence, other]}
    monkeypatch.setattr(render, "iter_records", lambda: [Path("loop.yaml")])
    monkeypatch.setattr(render, "load", lambda _: data)
    monkeypatch.setattr(render, "cached_meta", lambda _: None)
    for public in (True, False):
        pages = render.build(public=public)
        detail = pages[PAGES_DIR / "records/loop.html"]
        assert "https://pubmed.ncbi.nlm.nih.gov/456" in detail
        assert "Also relevant." in detail
        assert ("REVIEW ONLY" in detail) == (not public)
        for name in (("index.html", "home.html") if public else ("index.html",)):
            catalogue = pages[PAGES_DIR / name]
            assert "PMID:456" in catalogue and "2 publications" in catalogue
            assert 'data-content="-+-"' in catalogue


def test_catalogue_covers_all_native_records_and_pinned_assets():
    pages = render.build(public=True)
    records = render.iter_records()
    assert records
    for path in records:
        slug = path.stem
        assert f'href="records/records/{slug}.html"' in pages[PAGES_DIR / "home.html"]
        assert f'href="records/{slug}.html"' in pages[PAGES_DIR / "index.html"]
        record = pages[PAGES_DIR / f"records/{slug}.html"]
        assert render.load(path)["id"] in record
        assert 'href="../../guide/#source-credits"' in record
        assert "<blockquote" not in record
    for name in ("record-facets.css", "record-facets.js"):
        assert pages[PAGES_DIR / name].encode() == (PACKAGE_DIR / "claw_facets" / name).read_bytes()


def test_local_review_keeps_original_evidence():
    pages = render.build()
    assert PAGES_DIR / "home.html" not in pages
    assert "<blockquote>" in pages[PAGES_DIR / "records/gnra_tetraloop.html"]


def test_duplicate_stems_cannot_silently_overwrite_detail_pages(monkeypatch):
    monkeypatch.setattr(render, "iter_records", lambda: [Path("one/a.yaml"), Path("two/A.yaml")])
    monkeypatch.setattr(render, "load", lambda path: {"id": str(path), "trait_axis": "STRUCTURE"})
    with pytest.raises(ValueError, match="Duplicate record"):
        render.build(public=True)


@pytest.mark.parametrize("file", [
    "observations.json", "records/export.zip", "assets/private.tsv", "data/traits/sample.yaml",
    "references_cache/ref.pdf", "records/records/test.html",
])
def test_unexpected_public_files_or_excerpts_block_upload(tmp_path, file):
    dest = tmp_path / file
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text("<blockquote>PRIVATE QUOTATION</blockquote>", encoding="utf-8")
    with pytest.raises(ValueError, match="Pages"):
        docs.check_public_files(tmp_path)


@pytest.fixture
def generated_docs(tmp_path, monkeypatch):
    monkeypatch.setattr(docs, "DOCS", tmp_path)
    monkeypatch.setattr(docs, "BUILD_DIR", tmp_path / "build")
    docs.generate()
    return tmp_path


def test_schema_identifiers_are_readable_without_dead_links(generated_docs):
    elements = generated_docs / "elements"
    uri = "https://w3id.org/CultureBotAI/rnatraitsmech"
    assert f"URI: `{uri}`" in (elements / "index.md").read_text()
    date = (elements / "types/DateOrDatetime.md").read_text()
    assert date.count("`https://w3id.org/linkml/DateOrDatetime`") == 2
    reference = "https://linkml.io/linkml-model/latest/docs/DateOrDatetime/"
    assert date.count(f"[linkml:DateOrDatetime]({reference})") == 2
    assert f"URI: `{uri}`" in (elements / "schemas/rnatraitsmech.md").read_text()
    page = (elements / "classes/RNATraitRecord.md").read_text()
    assert f"`{uri}/class/RNATraitRecord`" in page
    assert f"from schema: `{uri}`" in page
    assert f"from_schema: {uri}" in page  # The YAML example stays verbatim.
    assert "](http://schema.org/name)" in (elements / "slots/name.md").read_text()


def test_large_diagrams_scroll_at_readable_scale(generated_docs):
    structure = (generated_docs / "structure.md").read_text()
    record = (generated_docs / "elements/classes/RNATraitRecord.md").read_text()
    for page in (structure, record):
        assert 'role="region" tabindex="0" aria-label="Schema diagram"' in page
        assert '<input type="checkbox"> Full size' in page
        assert "overflow: auto" in page
        assert "useMaxWidth: false" in page
    assert "[class list](elements/index.md#classes)" in structure
    assert 'click CurationEvent href "../../classes/CurationEvent/"' in record


def test_schema_type_headings_do_not_print_search_settings(generated_docs):
    types = generated_docs / "elements/types"
    assert (types / "DateOrDatetime.md").is_file()
    for page in types.glob("*.md"):
        assert "\n---\n\n# Type: " in page.read_text(), page.name
