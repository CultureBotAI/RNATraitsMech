"""Compare the finished Pages artifact with local evidence without fetching or printing sources."""

from __future__ import annotations

import json
import re
import unicodedata
from collections.abc import Iterator
from html import unescape
from html.parser import HTMLParser
from pathlib import Path

from . import paths, validate

# Match passages even if the artifact contains only part of a long cached paragraph.
# Use complete shorter quotations, but avoid indexing isolated words around an ellipsis.
_WINDOW = 40
_MIN_FRAGMENT = 16


def _compact(text: str) -> str:
    """Ignore formatting, including line wraps and tags that divide a word."""
    text = unicodedata.normalize("NFKC", unescape(text)).casefold()
    return re.sub(r"[\W_]+", "", text)


def _windows(text: str) -> Iterator[str]:
    for i in range(len(text) - _WINDOW + 1):
        yield text[i:i + _WINDOW]


def _cached_passages(path: Path) -> Iterator[str]:
    """Skip validator front matter, repeated title and credit lines."""
    text = path.read_text(encoding="utf-8")
    text = re.sub(r"\A---\n.*?^---[ \t]*$", "", text, count=1, flags=re.M | re.S)
    body = re.split(r"^## Content[ \t]*$", text, maxsplit=1, flags=re.M)[-1]
    for paragraph in re.split(r"\n\s*\n", body):
        if len(_compact(paragraph)) >= _MIN_FRAGMENT:
            yield paragraph


def _private_text(titles: set[str]) -> Iterator[str]:
    for path in validate.iter_records():
        for _, item in validate._evidence_items(validate.load(path)):
            if item.get("reference_title"):
                titles.add(_compact(item["reference_title"]))
            snippet = item.get("snippet")
            if snippet:
                yield snippet
                # The validator uses ellipses between independently sourced spans.
                for span in re.split(r"\.{3}|…", snippet):
                    if len(_compact(span)) >= _MIN_FRAGMENT:
                        yield span
            request = item.get("full_text_request") or {}
            if request.get("note"):
                yield request["note"]
            yield from request.get("claims_to_check") or []
    if paths.REFERENCES_DIR.is_symlink():
        raise ValueError("Pages cannot inspect a redirected reference cache")
    for path in paths.REFERENCES_DIR.rglob("*.md"):
        if path.is_symlink():
            raise ValueError("Pages cannot inspect a redirected cache entry")
        if path.is_file():
            yield from _cached_passages(path)


class _Page(HTMLParser):
    """Collect visible text across inline tags and check private review markup."""

    def __init__(self, relative: str):
        super().__init__(convert_charrefs=True)
        self.relative = relative
        self.text: list[str] = []
        self.extra: list[str] = []

    def handle_starttag(self, tag, attrs):
        classes = set((dict(attrs).get("class") or "").casefold().split())
        if (tag == "blockquote" and self.relative.startswith("records/")) or (
            {"badge", "access"} <= classes or "ft-request" in classes
        ):
            raise ValueError(f"Private review markup in Pages: {self.relative}")
        self.extra.extend(value for _, value in attrs if value)

    def handle_data(self, data):
        self.text.append(data)

    def handle_comment(self, data):
        self.extra.append(data)


def _strings(value: object) -> Iterator[str]:
    if isinstance(value, str):
        yield value
    elif isinstance(value, list):
        for item in value:
            yield from _strings(item)
    elif isinstance(value, dict):
        for key, item in value.items():
            yield key
            yield from _strings(item)


def _unique_fields(pairs):
    # Repeated keys would hide earlier values from the artifact check.
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate search field")
    return result


def _search_fields(text: str) -> Iterator[str]:
    try:
        index = json.loads(text, object_pairs_hook=_unique_fields)
    except ValueError:
        raise ValueError("Invalid Pages search/search_index.json") from None
    docs = index.get("docs") if isinstance(index, dict) else None
    if not isinstance(docs, list) or not all(isinstance(doc, dict) for doc in docs):
        raise ValueError("Invalid Pages search/search_index.json")
    yield from _strings(index)


class PageContent:
    """Build one in-memory index per build, also on CI where the cache is empty."""

    def __init__(self):
        self.short: set[str] = set()
        self.passages: set[str] = set()
        self.titles: set[str] = set()
        for source in _private_text(self.titles):
            text = _compact(source)
            if len(text) >= _WINDOW:
                self.passages.update(_windows(text))
            elif text:
                self.short.add(text)
        self.titles.discard("")

    def check(self, path: Path, relative: str) -> None:
        raw = path.read_text(encoding="utf-8")
        fields = _search_fields(raw) if relative == "search/search_index.json" else (raw,)
        for field in fields:
            page = _Page(relative)
            page.feed(unescape(field))
            page.close()
            for part in ("".join(page.text), *page.extra):
                if re.search(r"references_cache/[\w./-]+\.(?:md|pdf|xml)\b", part, re.I):
                    raise ValueError(f"Private cache path in Pages: {relative}")
                text = _compact(part)
                # Mask only the complete credited title where it occurs. The same
                # words in a stand-alone excerpt still need to be checked.
                for title in self.titles:
                    text = text.replace(title, "\0")
                if any(s in text for s in self.short) or not self.passages.isdisjoint(_windows(text)):
                    raise ValueError(f"Private source text in Pages: {relative}")
