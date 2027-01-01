"""Synthetic release checks for #79. No real publication text or network required."""

import json

import pytest
import yaml

from rnatraitsmech import docs, page_content, paths, validate

SEARCH = "search/search_index.json"
TITLE = "A credited study of distinctive folded molecules in the archive"


@pytest.fixture
def site(tmp_path, monkeypatch):
    root = tmp_path / "site"
    root.mkdir()
    record = tmp_path / "record.yaml"
    citation = {
        "reference": "PMID:123",
        "reference_title": TITLE,
        "snippet": "Synthetic evidence about folded molecules ... another independently quoted passage",
        "full_text_request": {"note": "Review this unpublished sample"},
    }
    data = {"mechanisms": [{"downstream": [{"evidence": [citation]}]}]}
    record.write_text(yaml.safe_dump(data), encoding="utf-8")
    monkeypatch.setattr(validate, "iter_records", lambda: [record])
    monkeypatch.setattr(paths, "REFERENCES_DIR", tmp_path / "references_cache")
    return root


def write_page(site, name, text):
    path = site / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def rejected(site, name, secret):
    with pytest.raises(ValueError, match="Pages") as error:
        docs.check_public_files(site)
    assert name in str(error.value)
    assert secret not in str(error.value)


def test_paragraph_in_record_blocks_upload_without_reference_cache(site):
    name = "records/records/loop.html"
    write_page(site, name, "<p>Synthetic evi<em>dence</em> about&nbsp;folded\nmolecules</p>")
    rejected(site, name, "Synthetic")


def cache_source():
    paths.REFERENCES_DIR.mkdir()
    (paths.REFERENCES_DIR / "PMID_123.md").write_text(
        f"---\nreference_id: PMID:123\ntitle: {TITLE}\n---\n# {TITLE}\n**Authors:** Authors\n\n"
        "## Content\n\nThe prefix and suffix of this abstract are absent from the page. "
        "A distinctive synthetic cache passage about uncommon observations in a private sample. "
        f"This final sentence is absent too.\n\n{TITLE}\n",
        encoding="utf-8",
    )


@pytest.mark.parametrize("name", ["records/records/example.html", "guide/index.html", SEARCH])
@pytest.mark.parametrize("material", [
    "ANOTHER independently <b>quoted</b>\u2009passage",
    "Review this <i>unpublished</i> sample",
    "Synthetic cache <em>passage</em>\nabout uncommon&nbsp;observations in a private sample",
])
def test_rejects_nested_evidence_requests_and_partial_cached_text(site, name, material):
    cache_source()
    page = f"<p>{material}</p>"
    if name == SEARCH:
        page = json.dumps({"docs": [{"location": "guide/", "text": page, "title": TITLE}]})
    write_page(site, name, page)
    rejected(site, name, material.split()[0])


@pytest.mark.parametrize("html", [
    "<BlOcKqUoTe>unrecognized quotation</BlOcKqUoTe>",
    '<span class="access extra badge">abstract only</span>',
    '<div class="ft-request">a request</div>',
    '<a data-search="another independently quoted passage">link</a>',
    "<!-- another independently quoted passage -->",
    '<a href="../references_cache/PMID_123.md">source</a>',
])
def test_review_material_in_record_markup(site, html):
    name = "records/index.html"
    write_page(site, name, html)
    rejected(site, name, "another independently")


@pytest.mark.parametrize("payload", [
    "{broken",
    '{"docs": {}}',
    '{"docs": [null]}',
    '{"docs": [{"text": "another independently quoted passage", "text": "ok"}]}',
    json.dumps({"docs": [{"text": "another &lt;b&gt;independently&lt;/b&gt; quoted passage"}]}),
    json.dumps({"docs": [{"title": "another independently quoted passage"}]}),
    json.dumps({"docs": [{"text": "Caf\u00e9 &amp; synthetic cache notes"}]}),
    json.dumps({"docs": [{"text": '<span class="badge access">cached</span>'}]}),
])
def test_search_must_be_readable_and_free_of_private_material(site, payload):
    paths.REFERENCES_DIR.mkdir()
    (paths.REFERENCES_DIR / "plain.md").write_text("Cafe\u0301 & synthetic cache notes", encoding="utf-8")
    write_page(site, SEARCH, payload)
    rejected(site, SEARCH, "synthetic cache")


def test_preserves_public_links_credit_and_schema_examples(site):
    cache_source()
    example = validate.load(docs.EXAMPLE)["mechanisms"][0]["downstream"][0]["evidence"][0]["snippet"]
    html = (f'<a href="https://pubmed.ncbi.nlm.nih.gov/123">{TITLE}</a>'
            f'<pre>snippet: {example}</pre><p>references_cache/ and full_text_request</p>')
    write_page(site, "records/records/example.html", html)
    write_page(site, "elements/classes/index.html", html)
    write_page(site, SEARCH, json.dumps({"docs": [{"title": TITLE, "text": html}]}))
    docs.check_public_files(site)


def test_partial_title_still_checked_against_cached_text(site):
    cache_source()
    name = "guide/index.html"
    write_page(site, name, "<p>A credited study of distinctive folded molecules in the</p>")
    rejected(site, name, "distinctive")


def test_symlink_to_allowed_file_still_fails(site):
    source = site.parent / "private.html"
    source.write_text("Local preview", encoding="utf-8")
    (site / "index.html").symlink_to(source)
    with pytest.raises(ValueError, match="symbolic link"):
        docs.check_public_files(site)


def test_redirected_cache_entry_is_not_read(site):
    paths.REFERENCES_DIR.mkdir()
    (paths.REFERENCES_DIR / "ref.md").symlink_to(site.parent / "unrelated.md")
    with pytest.raises(ValueError, match="redirected cache"):
        docs.check_public_files(site)


@pytest.mark.parametrize("html", [
    '<a data-search="another &quot;independently&quot; quoted passage">link</a>',
    '<a title="See &quot;another independently quoted passage&quot;">reference</a>',
    "<p>n&lt;k another independently quoted passage</p>",
])
def test_encoded_characters_remain_inside_html_values(site, html):
    name = "records/index.html"
    write_page(site, name, html)
    rejected(site, name, "independently")


def test_literal_examples_are_not_review_markup(site):
    text = '<code>&lt;span class=&quot;badge access&quot;&gt;</code>'
    write_page(site, "guide/index.html", text)
    write_page(site, SEARCH, json.dumps({"docs": [{"text": text}]}))
    docs.check_public_files(site)


def test_search_with_plain_inequality_keeps_the_enclosed_passage(site):
    text = "n<k another independently quoted passage; ratio > 2"
    write_page(site, SEARCH, json.dumps({"docs": [{"text": text}]}))
    rejected(site, SEARCH, "independently")


def set_evidence(site, *items):
    data = {"evidence": [{"reference": f"PMID:{i}", **item} for i, item in enumerate(items, 1)]}
    (site.parent / "record.yaml").write_text(yaml.safe_dump(data), encoding="utf-8")


def test_credited_title_inside_a_longer_excerpt_does_not_hide_it(site):
    name = "guide/index.html"
    text = "The study of loops measured nine controls"
    set_evidence(site, {"reference_title": "Study of loops", "snippet": text})
    write_page(site, name, f"<p>{text}</p>")
    rejected(site, name, "controls")


def test_overlapping_credits_exempt_only_their_own_occurrences(site):
    name = "guide/index.html"
    title = "Conserved RNA hairpins in bacteria"
    passage = "Conserved RNA hairpins"
    set_evidence(site, {"reference_title": "RNA hairpins"}, {"reference_title": title})
    paths.REFERENCES_DIR.mkdir()
    (paths.REFERENCES_DIR / "source.md").write_text(passage, encoding="utf-8")
    credit = f"<a>{title}</a>"
    write_page(site, name, credit)
    docs.check_public_files(site)
    write_page(site, name, credit + f"<p>{passage}</p>")
    rejected(site, name, "hairpins")


def test_short_request_labels_and_word_fragments_do_not_block_public_pages(site):
    request = {"note": "Abstract only", "claims_to_check": ["Table 1", "RNA hairpin"]}
    set_evidence(site, {"snippet": "rib", "full_text_request": request})
    write_page(site, "guide/index.html", "<p>Table 1. RNA hairpin in the ribosome. Abstract only.</p>")
    docs.check_public_files(site)


def test_short_complete_quotation_still_blocks_upload(site):
    set_evidence(site, {"snippet": "private note"})
    name = "records/loop.html"
    write_page(site, name, "<p>Found a pri<b>vate</b>&nbsp;note here</p>")
    rejected(site, name, "private")


@pytest.mark.parametrize("formatted", [
    "<em>archive</em>",
    "<data>archive</data>",
    '<i title="x <= y">archive</i>',
    '<i title="x == y">archive</i>',
    '<i title="x != y">archive</i>',
    '<i data-label!=y>archive</i>',
    '<i !="x">archive</i>',
    "<i !=x>archive</i>",
    "<i !=data-x>archive</i>",
    "<i class=title !=data-x>archive</i>",
    "<i class=title ==data-x>archive</i>",
    '<i class="title" ==data-x>archive</i>',
    "<i>arch<i class=title ==data-x />ive</i>",
    "<i>arch<i class=title !=data-x />ive</i>",
    "<i>arch<i a=1 ==data-x />ive</i>",
    "<i>arch<i !=data-x />ive</i>",
    "<i><i !=x>archive</i></i>",
    "<i>arch<i !=x />ive</i>",
    "<i != 'x'>archive</i>",
    '<i data-token="==" title="!=">archive</i>',
    '<i title="x &lt;= y">archive</i>',
    '<i data-label&lt;="y">archive</i>',
    '<i data-label&#60;="y">archive</i>',
    '<i &lt;="y">archive</i>',
    "<i &#60;='y'>archive</i>",
    '<i n<="y">archive</i>',
    '<i data-label&lt;=y>archive</i>',
    '<i aria-label&lt;=y>archive</i>',
    "<output>archive</output>",
    "<data hidden>archive</data>",
    "<data data-x>archive</data>",
    '<data data-x="">archive</data>',
    "<rt hidden>archive</rt>",
    '<data value="x"><data>archive</data></data>',
    '<data><data value="x"><data>archive</data></data></data>',
    '<data value="x"><data>arch</data><data>ive</data></data>',
    '<data value="x"><data>arch<data>ive</data></data></data>',
    "<data hidden><data>archive</data></data>",
    "&lt;data&gt;archive&lt;/data&gt;",
    '<b class="title">archive</b>',
    "&lt;em&gt;archive&lt;/em&gt;",
])
def test_formatted_title_is_still_a_complete_credit_in_search(site, formatted):
    cache_source()
    credit = TITLE.replace("archive", formatted)
    write_page(site, "guide/index.html", credit)
    write_page(site, SEARCH, json.dumps({"docs": [{"title": credit, "text": f"<p>{credit}</p>"}]}))
    docs.check_public_files(site)


@pytest.mark.parametrize("html", [
    "<p>private note</p>Next",
    "<p>Intro</p><span>private note</span>",
    "<h3>A</h3><h4>private note</h4>",
    "<dt>Header</dt><dd>private note</dd>",
    "<header>Item</header><main><pre>private note</pre></main><footer>More</footer>",
    "<table><tr><td>A</td><td>private note</td><td>B</td></tr></table>",
])
def test_short_quote_keeps_both_block_boundaries(site, html):
    set_evidence(site, {"snippet": "private note"})
    name = "guide/index.html"
    write_page(site, name, html)
    rejected(site, name, "private")


@pytest.mark.parametrize("tag", ['<span class="badge access">', '<div class="ft-request">'])
def test_decoded_tag_example_in_search_has_no_review_content(site, tag):
    write_page(site, SEARCH, json.dumps({"docs": [{"text": tag}]}))
    docs.check_public_files(site)
    secret, closing = ("cached", "</span>") if tag.startswith("<span") else ("request", "</div>")
    write_page(site, SEARCH, json.dumps({"docs": [{"text": tag + secret + closing}]}))
    rejected(site, SEARCH, secret)


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
def test_bracketed_word_in_source_text_is_not_lost(site, name):
    set_evidence(site, {"snippet": "private note"})
    value = "<p>&lt;private&gt; note</p>"
    if name == SEARCH:
        value = json.dumps({"docs": [{"text": "<private> note"}]})
    write_page(site, name, value)
    rejected(site, name, "private")


@pytest.mark.parametrize("example", [
    '<span class="badge access" title="cached">',
    '<div class="ft-request" data-note="request">',
])
def test_search_tag_with_review_attributes_is_not_a_bare_example(site, example):
    write_page(site, SEARCH, json.dumps({"docs": [{"text": example}]}))
    rejected(site, SEARCH, "cached" if "cached" in example else "request")


@pytest.mark.parametrize("name, field", [
    ("guide/index.html", "<p>&lt;data&gt; note</p>"),
    ("guide/index.html", '<a title="&lt;data&gt; note">credit</a>'),
    ("guide/index.html", "<p>&#60;DATA&#62; n<em>o</em>te</p>"),
    (SEARCH, "<data> note"),
    (SEARCH, "&lt;data&gt; note"),
    (SEARCH, "Before <data> note <data>after</data>"),
    (SEARCH, '<data> note <data value="x">after</data>'),
    (SEARCH, "<data>before</data> <data> note"),
    (SEARCH, '<data value="x">See <data> note</data>'),
    (SEARCH, '<data value="x"><data>intro</data> See <data> note</data>'),
    (SEARCH, "&lt;data value='x'&gt;See &lt;data&gt; note&lt;/data&gt;"),
])
def test_unmatched_html_name_can_be_source_text(site, name, field):
    set_evidence(site, {"snippet": "data note"})
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": field}]})
    write_page(site, name, field)
    rejected(site, name, "note")


@pytest.mark.parametrize("tag", ["em", "time", "script", "style", "title", "textarea"])
def test_literal_search_words_include_html_text_elements(site, tag):
    set_evidence(site, {"snippet": f"{tag} note"})
    write_page(site, SEARCH, json.dumps({"docs": [{"title": f"<{tag}> note"}]}))
    rejected(site, SEARCH, "note")


@pytest.mark.parametrize("field", [
    "<data>note</data>",
    '<data value="x">note</data>',
    "<data><data>note</data></data>",
    '<data value="x">See <data> note</data></data>',
    '<data value="x">See <data> note</data> <data>after</data></data>',
    '<data value="a"><data value="b">See <data> note</data></data></data>',
    '<data hidden>See <data> note</data></data>',
    "<data/> note",
    '<data value="x"><data/> note',
    "&lt;data&gt;note&lt;/data&gt;",
])
def test_matched_elements_do_not_contribute_tag_names(site, field):
    set_evidence(site, {"snippet": "data note"})
    write_page(site, "guide/index.html", field)
    write_page(site, SEARCH, json.dumps({"docs": [{"text": field}]}))
    docs.check_public_files(site)


def test_html_and_search_interpret_the_same_unclosed_tag_in_context(site):
    set_evidence(site, {"snippet": "data note"})
    write_page(site, "guide/index.html", "<data> note")
    docs.check_public_files(site)
    write_page(site, SEARCH, json.dumps({"docs": [{"text": "<data> note"}]}))
    rejected(site, SEARCH, "note")


@pytest.mark.parametrize("field", [
    "<br> note", "<input> note", "<p> note", "<li> note",
])
def test_standalone_site_tags_do_not_add_words(site, field):
    set_evidence(site, {"snippet": field})
    write_page(site, SEARCH, json.dumps({"docs": [{"text": field}]}))
    docs.check_public_files(site)


def test_credited_data_title_does_not_exempt_a_second_literal_occurrence(site):
    set_evidence(site, {"reference_title": "A data note", "snippet": "data note"})
    credit = "A <data>data</data> note"
    write_page(site, SEARCH, json.dumps({"docs": [{"text": credit}]}))
    docs.check_public_files(site)
    write_page(site, SEARCH, json.dumps({"docs": [{"text": f"{credit}. Also <data> note"}]}))
    rejected(site, SEARCH, "note")


@pytest.mark.parametrize("word", ["base", "track", "option"])
@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
def test_standalone_names_outside_site_vocabulary_keep_literal_reading(site, word, name):
    set_evidence(site, {"snippet": f"{word} pair"})
    field = f"<p>&lt;{word}&gt; pair</p>"
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": f"<{word}> pair"}]})
    write_page(site, name, field)
    rejected(site, name, "pair")


@pytest.mark.parametrize("field", ["<output>private note</output>", "<data hidden>private note</data>"])
def test_paired_elements_still_expose_their_content(site, field):
    set_evidence(site, {"snippet": "private note"})
    write_page(site, SEARCH, json.dumps({"docs": [{"text": field}]}))
    rejected(site, SEARCH, "note")


def test_real_base_element_does_not_supply_a_word(site):
    set_evidence(site, {"snippet": "base pair"})
    write_page(site, "guide/index.html", '<base href="https://example.org/">pair')
    docs.check_public_files(site)


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("field", [
    "<p>When 0<p and q>1 holds</p>",
    "<p>When 0<p <= q>1 holds</p>",
    "<p>When 0<p == q>1 holds</p>",
    "<p>When 0<p != q>1 holds</p>",
    "<i>When 0<i and q>1 holds</i>",
    '<b class="x">When 0<b and q>1 holds</b>',
    "<li>When 0<li and q>1 holds</li>",
    '<a href="u">When 0<a and q>1 holds</a>',
])
def test_comparison_survives_its_enclosing_end_tag(site, name, field):
    snippet = field.split(">", 1)[1].rsplit("</", 1)[0]
    set_evidence(site, {"snippet": snippet})
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": field}]})
    write_page(site, name, field)
    rejected(site, name, "holds")


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("tag", ["data", "em"])
def test_literal_inside_attributed_same_name_element(site, name, tag):
    set_evidence(site, {"snippet": f"{tag} note"})
    field = f'<{tag} class="x">See <{tag}> note</{tag}>'
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": field}]})
    else:
        field = field.replace("<", "&lt;").replace(">", "&gt;")
    write_page(site, name, field)
    rejected(site, name, "note")


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("field, snippet, reject", [
    ('See <i>When 0<i op="&lt;=" a<=j>0</i> holds', 'See When 0<i op="<=" a<=j>0 holds', True),
    ('See <i>When 0<i a<=j op="&lt;=">0</i> holds', 'See When 0<i a<=j op="<=">0 holds', True),
    ("When 0<i title=\"x<='y'\" <= j>0 holds", "When 0<i title=\"x<='y'\" <= j>0 holds", True),
    ('When 0<i data-a&lt;="1" <= j>0 holds', 'When 0<i data-a<="1" <= j>0 holds', True),
    ('When 0<i a<="1" b<=j>0 holds', 'When 0<i a<="1" b<=j>0 holds', True),
    ('When 0<i <= j<="k">0 holds', 'When 0<i <= j<="k">0 holds', True),
    ("When 0<i data-1<j>0 holds", "When 0<i data-1<j>0 holds", True),
    ("When 0<i data-1&lt;j>0 holds", "When 0<i data-1<j>0 holds", True),
    ('See <i>When 0<i k="1"<=j>0</i> holds', 'See When 0<i k="1"<=j>0 holds', True),
    ("When 0<i/<=j>0 holds", "When 0<i/<=j>0 holds", True),
    ("When 0<i data-x/&lt;=j>0 holds", "When 0<i data-x/<=j>0 holds", True),
    ('<data a="1"b="x <= y">See <data> note</data>', "data note", True),
    ('<data>archive 0<data k="1"<=j>1</data>', "data archive", False),
    ("When 0<i <= >0 holds", "When 0<i <= >0 holds", True),
    ("When 0<i n<=>0 holds", "When 0<i n<=>0 holds", True),
    ('<data n<="">archive</data>', "data n archive", False),
    ("See <i>When 0<i data-1 != j>0</i> holds", "See When 0<i data-1 != j>0 holds", True),
    ("See <i>When 0<i data-1 == j>0</i> holds", "See When 0<i data-1 == j>0 holds", True),
    ("See <i>When 0<i data-1 == data-2>0</i> holds", "See When 0<i data-1 == data-2>0 holds", True),
    ("See <i>When 0<i a == data-2>0</i> holds", "See When 0<i a == data-2>0 holds", True),
    ("See <i>When 0<i a=1 == data-2>0</i> holds", "See When 0<i a=1 == data-2>0 holds", True),
    ('<data a="=" data-x>archive</data>', "data a data x archive", False),
    ('<data a="=" data-x>See <data> note</data>', "data note", True),
    ("<data !=data-x>See <data> note</data>", "data note", True),
    ("<i class=title ==data-x>See <i> note</i>", "i note", True),
    ('<i class="title" ==data-x>See <i> note</i>', "i note", True),
    ("<i class=title !=data-x>See <i> note</i>", "i note", True),
    ("<i a=1 ==data-x>See <i> note</i>", "i note", True),
    ("0<i a=1 ==data-x>See <i> note</i>", "i note", True),
    ("0<i a=1 !=data-x>See <i> note</i>", "i note", True),
    ("See <i>When 0<i a=1 != data-2>0</i> holds", "See When 0<i a=1 != data-2>0 holds", True),
    ("When 0<i <= j<k>0 holds", "When 0<i <= j<k>0 holds", True),
    ("When 0<i <= j&lt;k>0 holds", "When 0<i <= j<k>0 holds", True),
    ("When 0<i <= n&#32;+&#32;1>0 holds", "When 0<i <= n + 1>0 holds", True),
    ("See <i>When 0<i a<b<=c>0</i> holds", "See When 0<i a<b<=c>0 holds", True),
    ("See <i>When 0<i <= j==k>0</i> holds", "See When 0<i <= j==k>0 holds", True),
    ("See <i>When 0<i a<=b, c<=d>0</i> holds", "See When 0<i a<=b, c<=d>0 holds", True),
    ('See <i>When 0<i k="1" a<=j>0</i> holds', 'See When 0<i k="1" a<=j>0 holds', True),
    ("See <i>When 0<i k=1 a<=j>0</i> holds", "See When 0<i k=1 a<=j>0 holds", True),
    ("See <i>When 0<i <= j open>0</i> holds", "See When 0<i <= j open>0 holds", True),
    ("<data>archive 0<data <= j<k>1</data>", "data archive", False),
    ("<data value=x&lt;&#61;y>archive</data>", "data value x y archive", False),
    ("<data data-x=a&lt;=b>archive</data>", "data data x a b archive", False),
    ("<data value=x&lt;&#61;y>See <data> note</data>", "data note", True),
    ("<data data-x=a&lt;=b>See <data> note</data>", "data note", True),
    ("When 0<i n-1<=j>0 holds", "When 0<i n-1<=j>0 holds", True),
    ("When 0<i -1<=j>0 holds", "When 0<i -1<=j>0 holds", True),
    ("When 0<i 0.5<=j>0 holds", "When 0<i 0.5<=j>0 holds", True),
    ("<data> pri<data>vate</data> note", "data private note", True),
    ("<data> pri<data>vate</data> note</data>", "data private note", False),
    ("See <i>When 0<i n+1<=j>0</i> holds", "See When 0<i n+1<=j>0 holds", True),
    ("See <i>When 0<i a[0]<=j>0</i> holds", "See When 0<i a[0]<=j>0 holds", True),
    ("See <i>When 0<i <= j <= k>0</i> holds", "See When 0<i <= j <= k>0 holds", True),
    ("See <i>When 0<i <=j<=k>0</i> holds", "See When 0<i <=j<=k>0 holds", True),
    ("See <i>When 0<i &lt;= j &lt;= k>0</i> holds", "See When 0<i <= j <= k>0 holds", True),
    ("<data>archive 0<data <= j <= k>1</data>", "data archive", False),
    ("See <i>When 0<i loop <= j>0</i> holds", "See When 0<i loop <= j>0 holds", True),
    ("See <i>When 0<i data-1 <= j>0</i> holds", "See When 0<i data-1 <= j>0 holds", True),
    ("See <i>When 0<i k=1 <= j>0</i> holds", "See When 0<i k=1 <= j>0 holds", True),
    ("See <i>When 0<i data-1 &lt;= j>0</i> holds", "See When 0<i data-1 <= j>0 holds", True),
    ("See <i>When 0<i k=1 &#60;= j>0</i> holds", "See When 0<i k=1 <= j>0 holds", True),
    ("See <i>When 0<i loop &lt;= j>0</i> holds", "See When 0<i loop <= j>0 holds", True),
    ('<data value="x">See <data> note</data> <data>after</data>', "data note", True),
    ("<data data-x>See <data> note</data>", "data note", True),
    ('<data data-x="">See <data> note</data>', "data note", True),
    ('<data data-x="x">See <data> note</data>', "data note", True),
    ("<data data-x>See <data> note</data></data>", "data note", False),
    ('<data value="a"><data value="b">See <data> note</data></data>', "data note", True),
    ('<data>outer <data value="x">See <data> note</data></data>', "data note", True),
    ('<data>outer <data value="x">See <data> note</data></data></data>', "data note", False),
    ('<data value="x">See <data> one <data> two</data></data>', "data one", True),
    ('<data value="x">See <data> one <data> two</data></data>', "data two", True),
    ('<data value="x">See <data> one <data> two</data></data></data>', "data one", False),
    ('<data value="x">See <data> one <data> two</data></data></data>', "data two", False),
    ("See <i>When 0<i and q>1</i> holds", "See When 0<i and q>1 holds", True),
    ("See <i>When 0<i <= j>0</i> holds", "See When 0<i <= j>0 holds", True),
    ("When 0<i == j>0 holds", "When 0<i == j>0 holds", True),
    ("When 0<i != j>0 holds", "When 0<i != j>0 holds", True),
    ("When 0 <i != j>0 holds", "When 0 <i != j>0 holds", True),
    ("See <i>When <b>0</b> <i != j>0</i> holds", "See When 0<i != j>0 holds", True),
    ("See <i>When <b>0</b> <i == j>0</i> holds", "See When 0<i == j>0 holds", True),
    ("When n<i != j>m holds", "When n<i != j>m holds", True),
    ("When n<p != j>m holds", "When n<p != j>m holds", True),
    ("When 1<b>2</b> <i == j>0 holds", "When 12<i == j>0 holds", True),
    ("See <i>When 0<i == j>0</i> holds", "See When 0<i == j>0 holds", True),
    ("See <i>When 0<i != j>0</i> holds", "See When 0<i != j>0 holds", True),
    ("See <i>When 0<i <=j>0</i> holds", "See When 0<i <=j>0 holds", True),
    ("See <i>When 0<i ==j>0</i> holds", "See When 0<i ==j>0 holds", True),
    ("See <i>When 0<i !=j>0</i> holds", "See When 0<i !=j>0 holds", True),
    ("<data>archive 0<data == j>1</data>", "data archive", False),
    ("<data>archive 0<data != j>1</data>", "data archive", False),
    ("See <i>When 0<i &lt;= j>0</i> holds", "See When 0<i <= j>0 holds", True),
    ("See <i>When 0<i n<=j>0</i> holds", "See When 0<i n<=j>0 holds", True),
    ("See <i>When 0<i n&lt;=j>0</i> holds", "See When 0<i n<=j>0 holds", True),
    ("See <i>When 0<i n&#60;=j>0</i> holds", "See When 0<i n<=j>0 holds", True),
    ("<data>archive 0<data <= j>1</data>", "data archive", False),
    ("<data value=x>archive</data>", "data value x archive", False),
    ("<data>archive 0<data and q>1</data>", "data archive", False),
    ('<data value="x"><data>archive</data> 0<data and q>1</data>', "data archive", False),
    ("<data>archive 0<data and q/>1</data>", "data archive", False),
])
def test_comparisons_and_ambiguous_siblings_preserve_surrounding_text(site, name, field, snippet, reject):
    set_evidence(site, {"snippet": snippet})
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": field}]})
    else:
        field = field.replace("<", "&lt;").replace(">", "&gt;")
    write_page(site, name, field)
    if reject:
        rejected(site, name, snippet)
    else:
        docs.check_public_files(site)


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("operand", ["&quot;x&quot;", "&#39;x&#39;"])
def test_encoded_quotes_do_not_delimit_an_attribute(site, name, operand):
    set_evidence(site, {"snippet": 'When 0<i <= "x">0 holds'})
    field = f"When 0<i <= {operand}>0 holds"
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": field}]})
    else:
        # Preserve the entity spelling through the guide's outer HTML layer.
        field = field.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    write_page(site, name, field)
    rejected(site, name, "holds")


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("operator", ["<=", "==", "!="])
def test_quoted_comparison_attribute_still_checked_for_source_text(site, name, operator):
    field = f'<i title="x {operator} y another independently quoted passage">credit</i>'
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": field}]})
    write_page(site, name, field)
    rejected(site, name, "independently")


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
def test_operator_like_attribute_value_is_checked_separately(site, name):
    field = '<i &lt;="another independently quoted passage">archive</i>'
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": field}]})
    write_page(site, name, field)
    rejected(site, name, "independently")


@pytest.mark.parametrize("operator", ["==", "!="])
def test_comparison_in_credit_does_not_exempt_a_second_occurrence(site, operator):
    phrase = f"When 0<i {operator} j>0 holds"
    title = f"Study of {phrase} in loops"
    set_evidence(site, {"reference_title": title, "snippet": phrase})
    write_page(site, SEARCH, json.dumps({"docs": [{"text": title}]}))
    docs.check_public_files(site)
    write_page(site, SEARCH, json.dumps({"docs": [{"text": f"{title}. Also {phrase}"}]}))
    rejected(site, SEARCH, "holds")


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("prefix", ["", "U2 ", "U<b>2</b> ", "Cas9 ", "RN<b>A</b>", "<p>0</p>", "_"])
@pytest.mark.parametrize("operator", ["==", "!="])
@pytest.mark.parametrize("operand", ["x", "data-x"])
def test_punctuation_attribute_keeps_a_possible_inner_word(site, name, prefix, operator, operand):
    set_evidence(site, {"snippet": "i note"})
    field = f"{prefix}<i {operator}{operand}>See <i> note</i>"
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": field}]})
    else:
        field = field.replace("<", "&lt;").replace(">", "&gt;")
    write_page(site, name, field)
    rejected(site, name, "note")


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("operator", ["==", "!="])
@pytest.mark.parametrize("opening", ["<i>", "<i !=x>"])
@pytest.mark.parametrize("private", ["credit", "comparison"])
def test_comparison_and_later_credit_are_checked_independently(site, name, operator, opening, private):
    phrase = f"When 0<i {operator} j>0 holds"
    title = "Study of RNA folding motif"
    field = f"{phrase}. Study of {opening}RNA folding</i> motif"
    if opening == "<i !=x>":
        field = f"<p>{phrase}</p><p>Study of {opening}RNA folding</i> motif</p>"
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": field}]})
    else:
        field = field.replace("<", "&lt;").replace(">", "&gt;")
    write_page(site, name, field)
    if private == "comparison":
        set_evidence(site, {"reference_title": title, "snippet": phrase})
        rejected(site, name, "holds")
    else:
        set_evidence(site, {"reference_title": title, "snippet": "RNA folding motif"})
        docs.check_public_files(site)


@pytest.mark.parametrize(
    "prefix, label",
    [("a ", "a "), ("U2 ", "U2 "), ("p53 ", "p53 "), ("RN<b>A</b>", "RNA "), ("", "")],
)
@pytest.mark.parametrize("operator", ["==", "!="])
def test_title_before_punctuation_attribute_is_not_a_variable(site, prefix, label, operator):
    title = f"Study of {label}folded RNA motif"
    set_evidence(site, {"reference_title": title, "snippet": "folded RNA motif"})
    field = f"Study of {prefix}<i {operator}x> folded RNA</i> motif"
    write_page(site, SEARCH, json.dumps({"docs": [{"title": field}]}))
    docs.check_public_files(site)


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("operator", ["==", "!="])
def test_comparison_operand_keeps_its_credit_but_not_a_repeat(site, name, operator):
    operand = "stem-loop-energy"
    title = f"Study of 0<i {operator} {operand}>1 in loops"
    set_evidence(site, {"reference_title": title, "snippet": operand})
    for repeat in ("", operand, f"0<i {operator} {operand}>2"):
        field = f"{title}. Also {repeat}" if repeat else title
        if name == SEARCH:
            field = json.dumps({"docs": [{"title": field}]})
        else:
            field = field.replace("<", "&lt;").replace(">", "&gt;")
        write_page(site, name, field)
        if repeat:
            rejected(site, name, operand)
        else:
            docs.check_public_files(site)


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("operator", ["==", "!="])
@pytest.mark.parametrize("prefix, content", [
    ("<p>0</p><p>", "See <i> note</i>"),
    ("<p>0</p><p>", "1 <i> note</i>"),
    ("<p>0 ", "See <i> note</i>"),
    ("<p>0 ", " <b>S</b>ee <i> note</i>"),
    ("<p>0 ", "<i {}y>See <i> note</i></i>"),
])
@pytest.mark.parametrize("operand", ["x", "data-x"])
def test_number_before_possible_wrapper_keeps_its_inner_word(site, name, operator, prefix, content, operand):
    set_evidence(site, {"snippet": "i note"})
    for paired in (False, True):
        wrapper = f"<i {operator}{operand}>{content.format(operator)}"
        if paired:
            wrapper += "</i>"
        if name == SEARCH:
            page = json.dumps({"docs": [{"text": f"{prefix}{wrapper}</p>"}]})
        else:
            escaped = wrapper.replace("<", "&lt;").replace(">", "&gt;")
            page = f"{prefix}{escaped}</p>"
        write_page(site, name, page)
        if paired:
            docs.check_public_files(site)
        else:
            rejected(site, name, "note")


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("operator", ["==", "!="])
@pytest.mark.parametrize("field, snippet", [
    ("0<i {}folded&#32;RNA&#32;motif>0", "folded RNA motif"),
    ("0<a {}&#115;tem-loop-energy>x</a>", "stem-loop-energy"),
    ("0<i {}alpha&amp;beta-motif>0", "alpha&beta-motif"),
])
def test_comparison_operand_with_character_references(site, name, operator, field, snippet):
    set_evidence(site, {"snippet": snippet})
    text = field.format(operator)
    if name == SEARCH:
        text = json.dumps({"docs": [{"text": text}]})
    write_page(site, name, text)
    rejected(site, name, snippet)


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("operator", ["==", "!="])
@pytest.mark.parametrize("filename", ["pmid.pdf", "&#112;mid.pdf"])
def test_comparison_operand_cannot_hide_a_cache_path(site, name, operator, filename):
    field = f"0<i {operator}references_cache/{filename}>0"
    if name == SEARCH:
        field = json.dumps({"docs": [{"text": field}]})
    write_page(site, name, field)
    rejected(site, name, "mid.pdf")


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("operator", ["==", "!="])
@pytest.mark.parametrize("kind", ["cached", "wrapper"])
def test_only_same_title_positions_share_credit(site, name, operator, kind):
    if kind == "cached":
        passage = "An unusually distinctive synthetic title for a sample archive"
        title = f"{passage} When 0<i {operator} j>0 holds"
        credit = title
        set_evidence(site, {"reference_title": title})
        paths.REFERENCES_DIR.mkdir()
        (paths.REFERENCES_DIR / "title.md").write_text(title, encoding="utf-8")
    else:
        passage = "RNA folding motif"
        title = f"Study of 0 {passage}"
        credit = f"Study of 0 <i {operator}x>RNA folding</i> motif"
        set_evidence(site, {"reference_title": title, "snippet": passage})

    def write(text):
        if name == SEARCH:
            text = json.dumps({"docs": [{"text": text}]})
        else:
            text = text.replace("<", "&lt;").replace(">", "&gt;")
        write_page(site, name, text)

    write(credit)
    docs.check_public_files(site)
    write(f"See {credit}. Also {credit}.")
    docs.check_public_files(site)
    for text in (passage, f"{passage}. See {credit}", f"{credit}. Also {passage}"):
        write(text)
        rejected(site, name, passage)

    if name == SEARCH:
        text = json.dumps({"docs": [{"title": credit, "text": passage}]})
    else:
        text = f'<a title="{passage}">{credit}</a>'
    write_page(site, name, text)
    rejected(site, name, passage)


@pytest.mark.parametrize("snippet", ["secret-operand", "motif outside", "inside study of 0"])
def test_alternative_credit_never_covers_extra_words(site, snippet):
    title = "Study of 0 RNA folding motif"
    text = "Inside study of 0 <i !=secret-operand>RNA folding</i> motif outside"
    set_evidence(site, {"reference_title": title, "snippet": snippet})
    write_page(site, SEARCH, json.dumps({"docs": [{"text": text}]}))
    rejected(site, SEARCH, snippet)


@pytest.mark.parametrize("name", ["guide/index.html", SEARCH])
@pytest.mark.parametrize("join", ["", " ", "&nbsp;"])
def test_credit_can_start_next_to_a_number_across_markup(site, name, join):
    title = "Study of 0 RNA folding motif"
    snippet = "RNA folding motif"
    set_evidence(site, {"reference_title": title, "snippet": snippet})
    for tail in ("", f". {snippet}"):
        text = f"Study of 0{join}<i !=x>RNA <b>folding</b></i> motif{tail}"
        if name == SEARCH:
            text = json.dumps({"docs": [{"title": text}]})
        write_page(site, name, text)
        if tail:
            rejected(site, name, snippet)
        else:
            docs.check_public_files(site)


@pytest.mark.parametrize("extra", [
    '<i title="RNA folding motif"></i>', "<!-- RNA folding motif -->",
    "RNA folding motif", "RNA <i>folding</i> motif",
])
def test_different_occurrences_cannot_share_a_title_position(site, extra):
    set_evidence(site, {"reference_title": "Study of 0 RNA folding motif", "snippet": "RNA folding motif"})
    field = f"{extra}. Study of 0 <i !=x>RNA folding</i> motif."
    write_page(site, SEARCH, json.dumps({"docs": [{"text": field}]}))
    rejected(site, SEARCH, "motif")


def test_uncreditable_cached_window_stops_before_position_tracking(site, monkeypatch):
    passage = " ".join(f"synthetic observation {i}" for i in range(250))
    paths.REFERENCES_DIR.mkdir()
    (paths.REFERENCES_DIR / "article.md").write_text(passage, encoding="utf-8")
    text = f"0<i == j>0. {passage}"
    write_page(site, SEARCH, json.dumps({"docs": [{"text": text}]}))

    def unexpected_alignment(*args):
        pytest.fail("A passage absent from every title does not require position tracking")

    monkeypatch.setattr(page_content._Reading, "compact_positions", unexpected_alignment)
    rejected(site, SEARCH, "observation")
