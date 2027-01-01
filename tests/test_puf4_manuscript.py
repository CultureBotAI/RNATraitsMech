"""Exercise the #377 PMC checks with invented paragraphs and an artificial RNA, 2027-01-01."""

import hashlib

import pytest

from scripts.adhoc import verify_puf4_example as checker

RNA = "C" * 9
PARAGRAPHS = {
    "P9": f"HO endonuclease mRNA, {RNA} (test)",
    "P25": "Construct 536–888 and four additional residues.",
    "P27": "Nine bases in the recognition segment.",
    "P28": "Apo model via 1M8Z. Complex via 3BWT. B562–885. Two other bases disordered.",
    "P31": "3BWT apo. 3BX2 complex. 3BX3 variant.",
}


@pytest.fixture
def manuscript(monkeypatch):
    assert set(checker.PARAGRAPHS) == PARAGRAPHS.keys()
    monkeypatch.setattr(checker, "PARAGRAPHS",
                        {k: hashlib.sha256(v.encode()).hexdigest() for k, v in PARAGRAPHS.items()})
    methods = "".join(f'<p id="{k}">{v}</p>' for k, v in PARAGRAPHS.items() if k != "P9")
    methods = methods.replace("B562–885", "<em>B562</em>&ndash;885")
    return f"""<html><head>
    <meta name="citation_pmid" content="18327269">
    <meta name="citation_title" content="{checker.TITLE.rstrip('.')}">
    <meta name="citation_doi" content="10.1038/nsmb.1390">
    <meta name="citation_abstract_html_url" content="https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/">
    </head><body>
    <p id="P9"><em>HO</em> endonuclease
    mRNA, {RNA} (test)</p>
    {methods}</body></html>"""


@pytest.mark.parametrize(("target", "replacement"), [
    ("18327269", "12202039"), ("PMC2802072", "PMC3063405"), ("nsmb.1390", "nsmb.1391"),
    ("Puf4p", "PUM1"), ("536", "554"), ("Nine", "Eleven"), ("885", "884"),
    ("1M8Z", "1M8Y"), ("via 3BWT", "via 3BX3"), ("Two other", "Zero other"),
    ("3BX2 complex", "3BX3 complex"), ('id="P28"', 'id="P29"'), ("HO", "other"),
    ("(test)", "(mutant only)"),
    ("</body>", '<p id="P31">other</p></body>'),
    ("</head>", '<meta name="citation_pmid" content="18327269"></head>'),
])
def test_recheck_manuscript(manuscript, target, replacement):
    checker.check_manuscript(manuscript.encode(), RNA)
    assert target in manuscript
    with pytest.raises(ValueError):
        checker.check_manuscript(manuscript.replace(target, replacement).encode(), RNA)


@pytest.mark.parametrize("attrs", [
    'name="other" name="citation_pmid" content="18327269"',
    'name="citation_pmid" name="other" content="18327269"',
    'name="citation_pmid" name="citation_pmid" content="18327269"',
    'NAME="other" name="citation_pmid" content="18327269"',
    'name="citation_pmid" content="12202039" content="18327269"',
    'name="citation_pmid" content="18327269" content="12202039"',
    'name="citation_pmid" content="18327269" content="18327269"',
    'name="citation_pmid" CONTENT="12202039" content="18327269"',
])
def test_duplicate_attributes_cannot_assign_citation(manuscript, attrs):
    target = '<meta name="citation_pmid" content="18327269">'
    assert manuscript.count(target) == 1
    broken = manuscript.replace(target, f"<meta {attrs}>")
    with pytest.raises(ValueError, match="Ambiguous manuscript metadata"):
        checker.check_manuscript(broken.encode(), RNA)


@pytest.mark.parametrize("attrs", [
    'id="other" id="P9"', 'id="P9" id="other"', 'id="P9" id="P9"', 'ID="other" id="P9"',
])
def test_duplicate_id_attributes_cannot_assign_paragraph(manuscript, attrs):
    # Keep the reviewed text intact so only the paragraph identity changes.
    broken = manuscript.replace('<p id="P9">', f"<p {attrs}>")
    with pytest.raises(ValueError, match="Ambiguous manuscript paragraph"):
        checker.check_manuscript(broken.encode(), RNA)


@pytest.mark.parametrize("tag", ["<p>", '<p id="other">', '<p id="P28">'])
def test_nested_paragraph_cannot_supply_assignment(manuscript, tag):
    # Even if the normalized text would be identical, the paragraph boundary changed.
    broken = manuscript.replace('<p id="P9">', '<p id="P9">' + tag)
    with pytest.raises(ValueError, match="Ambiguous manuscript paragraph"):
        checker.check_manuscript(broken.encode(), RNA)


@pytest.mark.parametrize(("opening", "closing"), [
    ("<div>", "</div>"), ("<table>", "</table>"), ("</body>", ""),
    ("<em>", ""), ("<em/>", ""), ("<sup>", "</em>"), ("<a>", "<a></a></a>"),
])
def test_text_outside_reviewed_inline_markup(manuscript, opening, closing):
    # Each substitution keeps the normalized text unchanged in HTMLParser.
    broken = manuscript.replace("mRNA,", opening + "mRNA,").replace("(test)", "(test)" + closing)
    with pytest.raises(ValueError, match="Ambiguous manuscript paragraph"):
        checker.check_manuscript(broken.encode(), RNA)


def test_balanced_manuscript_markup(manuscript):
    wrapped = manuscript.replace("(test)", "<a><sup>(test)</sup></a>")
    checker.check_manuscript(wrapped.encode(), RNA)


def test_deposited_rna_must_match_paper(manuscript):
    with pytest.raises(ValueError, match="recognition sequence"):
        checker.check_manuscript(manuscript.encode(), "G" * 9)
