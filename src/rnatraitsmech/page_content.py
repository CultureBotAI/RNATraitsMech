"""Compare the finished Pages artifact with local evidence without fetching or printing sources."""

from __future__ import annotations

import dataclasses
import json
import re
import unicodedata
from collections.abc import Iterable, Iterator
from html import unescape
from html.parser import HTMLParser
from itertools import accumulate
from pathlib import Path

from . import paths, validate

# Match passages even if the artifact contains only part of a long cached paragraph.
# Use complete shorter quotations, but avoid indexing isolated words around an ellipsis.
_WINDOW = 40
_MIN_FRAGMENT = 16
_SEARCH = "search/search_index.json"
_CACHE_PATH = re.compile(r"references_cache/[\w./-]+\.(?:md|pdf|xml)\b", re.I)
# HTMLParser drops the quotes in attribute values. Match the original text
# so only a standalone operator followed by one unquoted operand qualifies.
_EQUALITY = re.compile(r"""<[^\s/>]+\s+(?:==|!=)\s*[^\s<>"'=]+\s*>""")
# HTMLParser strips quote delimiters and accepts adjacent attributes after
# a closing quote or a slash. Check one complete assignment at a time.
# The last group is None for a quoted value and may be empty otherwise.
_ASSIGNMENT = re.compile(
    r"""(?<=['"/\t\n\r\f ])([^\t\n\r\f />][^\t\n\r\f />=]*)[\t\n\r\f ]*=[\t\n\r\f ]*"""
    r"""(?:"[^"]*"|'[^']*'|((?!["'])[^>\t\n\r\f ]*))"""
)
# Keep paragraph boundaries when decoded text goes through the parser again.
_PARAGRAPH = "\u2029"
# Whitespace within a block followed by a word beginning with a letter.
_PROSE = re.compile(r"[^\S\u2029]*[^\W\d_]\w+")
_BLOCKS = {
    "address", "article", "aside", "blockquote", "br", "caption", "dd", "details", "dialog", "div",
    "dl", "dt", "fieldset", "figcaption", "figure", "footer", "form", "h1", "h2", "h3", "h4", "h5",
    "h6", "header", "hgroup", "hr", "li", "main", "menu", "nav", "ol", "p", "pre", "section",
    "summary", "table", "tbody", "td", "tfoot", "th", "thead", "title", "tr", "ul",
}


# These site elements often appear without an end tag. Keep the set narrow:
# <base> pair, for instance, is a plausible phrase in decoded scientific text.
_STANDALONE = {
    "br", "hr", "img", "input", "link", "meta", "source", "wbr", "html", "head", "body", "li",
    "dt", "dd", "p", "rt", "rp", "thead", "tbody", "tfoot", "tr", "td", "th",
}
_MARKUP = _BLOCKS | _STANDALONE | {
    "area", "base", "col", "embed", "param", "track", "optgroup", "option", "colgroup", "output",
    "a", "abbr", "audio", "b", "bdi", "bdo", "button", "cite", "code", "data", "del", "dfn",
    "em", "i", "ins", "kbd", "label", "mark", "noscript",
    "picture", "q", "ruby", "s", "samp", "script", "select", "small", "span",
    "strong", "style", "sub", "sup", "svg", "template", "textarea", "time", "u", "var", "video",
}
# These flags can appear without a value in the site's markup. Other
# valueless words may be part of a comparison parsed as an opening tag.
_FLAGS = {
    "allowfullscreen", "async", "autofocus", "autoplay", "checked", "controls", "default", "defer",
    "disabled", "download", "formnovalidate", "hidden", "inert", "ismap", "itemscope", "loop",
    "multiple", "muted", "nomodule", "novalidate", "open", "playsinline", "readonly", "required",
    "reversed", "selected",
}


def _comparison_assignment(raw: str, attrs) -> bool:
    # In "n<=j" the name is "n<". Decode names only after identifying
    # delimiters. An entity such as &quot; cannot start a quoted value.
    data_operand = any(key.startswith("data-") and value is None for key, value in attrs)
    for index, match in enumerate(_ASSIGNMENT.finditer(raw)):
        name, unquoted = match.groups()
        if unquoted is None:
            continue
        # In "data-1 != j" or "a == data-2" an operand can look like
        # an empty data attribute. The parser can split == across the
        # assignment delimiter and either the name or the bare value.
        if data_operand and (name in {"!", "="} or unquoted == "="):
            return True
        # Only an earlier assignment can supply the left side here
        # (a=1 == data-2). Standalone operators use the contextual
        # equality check, which can also read them as wrappers.
        if index > 0 and name == "=" and unquoted.lower().startswith("data-"):
            return True
        # A custom attribute can have an encoded suffix (data-x&lt;=y).
        if name.endswith("<") or (
            not name.lower().startswith(("data-", "aria-")) and unescape(name).endswith("<")
        ):
            return True
    return False


def _has_left_operand(text: str) -> bool:
    """Accept a complete number or an adjacent one-letter variable."""
    text = text.rpartition(_PARAGRAPH)[2]
    match = re.search(r"\b(\w+)\s*\Z", text)
    if not match:
        return False
    word = match[1]
    return word.isdecimal() or (len(word) == 1 and word.isalpha() and match.end(1) == len(text))


def _words(text: str) -> list[str]:
    text = unicodedata.normalize("NFKC", unescape(text)).casefold()
    return re.findall(r"[^\W_]+", text)


def _compact(text: str) -> str:
    """Ignore formatting, including line wraps and tags that divide a word."""
    return "".join(_words(text))


def _positions(text: str, phrase: str) -> Iterator[int]:
    """Include overlapping occurrences, even when one title contains another."""
    pos = text.find(phrase)
    while pos != -1:
        yield pos
        pos = text.find(phrase, pos + 1)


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
            # Short work instructions ("Table 1") are common in the public guides.
            for note in (request.get("note"), *(request.get("claims_to_check") or [])):
                if note and len(_compact(note)) >= _MIN_FRAGMENT:
                    yield note
    if paths.REFERENCES_DIR.is_symlink():
        raise ValueError("Pages cannot inspect a redirected reference cache")
    for path in paths.REFERENCES_DIR.rglob("*.md"):
        if path.is_symlink():
            raise ValueError("Pages cannot inspect a redirected cache entry")
        if path.is_file():
            yield from _cached_passages(path)


@dataclasses.dataclass
class _Opening:
    """Positions in the literal reading, retained until a matching close."""

    word: int | None = None
    words: list[int] = dataclasses.field(default_factory=list)
    paired: list[int] = dataclasses.field(default_factory=list)


@dataclasses.dataclass
class _Reading:
    """One rendering of a field. Only shared data characters have positions."""

    value: str
    positions: list[int] | None = None

    def compact_positions(self, text: str) -> list[int]:
        """Align with the exact string used for matching or decline to transfer credit."""
        if self.positions is None:
            return []
        letters = []
        positions = []
        for char, pos in zip(self.value, self.positions, strict=True):
            folded = unicodedata.normalize("NFKC", char).casefold()
            for letter in folded:
                if letter.isalnum():
                    letters.append(letter)
                    positions.append(pos)
        return positions if "".join(letters) == text else []


class _Page(HTMLParser):
    """Collect visible text across inline tags and check private review markup."""

    def __init__(self, relative: str | None, field: str):
        super().__init__(convert_charrefs=True)
        self.relative = relative
        self.field = field
        self.text: list[str] = []
        self.operand_start = 0
        self.operators: dict[tuple[int, int], int] = {}
        self.wrappers: set[tuple[int, int]] = set()
        self.literal: list[str] = []
        self.data_slots: list[tuple[int, int, tuple[int, int]]] = []
        self.extra: list[str] = []
        self.ambiguous = relative in (None, _SEARCH)
        self.openings: dict[str, list[_Opening]] = {}
        if self.ambiguous:
            # An unmatched <script> or <title> can otherwise swallow the rest
            # of a text field. Keep the standard parser modes for HTML files.
            self.CDATA_CONTENT_ELEMENTS = ()
            self.RCDATA_CONTENT_ELEMENTS = ()

    def handle_startendtag(self, tag, attrs):
        # Inspect attributes without consuming an enclosing element's end.
        self.handle_starttag(tag, attrs, self_closed=True)

    def handle_starttag(self, tag, attrs, *, self_closed=False):
        classes = set((dict(attrs).get("class") or "").casefold().split())
        # A search field may be a literal opening tag from a code example.
        example = (
            self.relative == _SEARCH
            and len(attrs) == 1
            and ((tag == "span" and classes == {"badge", "access"})
                 or (tag == "div" and classes == {"ft-request"}))
            and self.field.strip() == self.get_starttag_text()
        )
        if self.relative and not example and (
            (tag == "blockquote" and self.relative.startswith("records/"))
            or {"badge", "access"} <= classes or "ft-request" in classes
        ):
            raise ValueError(f"Private review markup in Pages: {self.relative}")
        raw = self.get_starttag_text()
        # "U<b>2</b>" must read as U2, while "<b>0</b> " ends in a number.
        # Join only the current run, and only for an operator candidate.
        equality = (
            not self_closed and _EQUALITY.fullmatch(raw) is not None
            and self.getpos() not in self.wrappers
            and _has_left_operand("".join(self.text[self.operand_start:]))
        )
        if not equality:
            # A comparison's operand is already inspected in its full context.
            # Inspect actual attribute values independently of surrounding credits.
            self.extra.extend(value for _, value in attrs if value)

        comparison = (
            equality or _comparison_assignment(raw, attrs)
            or any(
                value is None and name not in _FLAGS
                and (not name.startswith("data-") or "<" in unescape(name))
                for name, value in attrs
            )
        )
        if tag in _BLOCKS:
            self.text.append(_PARAGRAPH)
            if not comparison:
                self.literal.append(_PARAGRAPH)
        if equality and self.ambiguous:
            self.operators[self.getpos()] = len(self.text)
        # Switching to the wrapper reading must not let an adjacent tag
        # reuse this comparison's left operand.
        if comparison or tag in _BLOCKS or self.getpos() in self.wrappers:
            self.operand_start = len(self.text)
        if comparison:
            # In <i>0<i != j>0</i> the end still belongs to the outer i.
            self.literal.append(raw)

        if self_closed or comparison:
            return

        opening = _Opening()
        stack = self.openings.setdefault(tag, [])
        if self.ambiguous and stack and stack[-1].word is None:
            # Share pending words through attributed wrappers. A bare parent
            # starts a new group because it may itself be a literal word.
            opening.words = stack[-1].words
        stack.append(opening)
        if not attrs and tag not in _STANDALONE and (self.ambiguous or tag not in _MARKUP):
            opening.word = len(self.literal)
            self.literal.append(f" {tag} ")
        elif tag not in _MARKUP:
            opening.word = len(self.literal)
            self.literal.append(raw)

    def handle_endtag(self, tag):
        if stack := self.openings.get(tag):
            opening = stack.pop()
            if opening.word is not None:
                opening.words.append(opening.word)
            if self.ambiguous and stack:
                if stack[-1].word is not None:
                    # A pair within a bare word might just format text. Save
                    # its slots once so we can also try that reading.
                    stack[0].paired.extend(opening.words)
            else:
                for slot in opening.words + opening.paired:
                    self.literal[slot] = ""
        if tag in _BLOCKS:
            self.handle_data(_PARAGRAPH)
            self.operand_start = len(self.text)

    def handle_data(self, data):
        self.data_slots.append((len(self.text), len(self.literal), self.getpos()))
        self.text.append(data)
        self.literal.append(data)

    def handle_comment(self, data):
        self.extra.append(data)

    def literal_readings(self, source: _Reading, seen: set[str]) -> Iterator[_Reading]:
        """Try both readings of nested names without branching at each tag."""
        if "".join(self.literal) not in seen:
            yield self.reading(source, self.literal)
        paired = [slot for stack in self.openings.values() if stack for slot in stack[0].paired]
        if paired:
            # In "<data> pri<data>vate</data>" the first data may be literal
            # while the inner pair joins the two pieces of the word.
            mixed = self.literal.copy()
            for slot in paired:
                mixed[slot] = ""
            if "".join(mixed) not in seen:
                yield self.reading(source, mixed)

    def reading(self, source: _Reading, literal: list[str] | None = None) -> _Reading:
        """Map data callbacks to the same positions in each reading, excluding tag words."""
        chunks = self.text if literal is None else literal
        offsets = list(accumulate(map(len, chunks), initial=0))
        positions = [-1] * offsets[-1]
        lines = [0, *(m.end() for m in re.finditer("\n", source.value))]
        for visible_slot, literal_slot, (line, column) in self.data_slots:
            slot = visible_slot if literal is None else literal_slot
            data = chunks[slot]
            start = lines[line - 1] + column
            lo, hi = offsets[slot:slot + 2]
            if source.positions is None:
                # The same decoded callback supplies both streams on the first pass.
                positions[lo:hi] = range(start, start + len(data))
            elif source.value.startswith(data, start):
                # Carry exact positions through the nested pass. Additional entity
                # expansion makes this range uncertain, so leave it unshared.
                positions[lo:hi] = source.positions[start:start + len(data)]
        return _Reading("".join(chunks), positions)


def _parts(source: _Reading, relative: str | None, extra: list[str]) -> Iterator[_Reading]:
    """Keep the readings of one field together, with attributes and comments separate."""
    field = source.value
    page = _Page(relative, field)
    page.feed(field)
    page.close()
    visible = "".join(page.text)
    literal = "".join(page.literal)
    extra.extend(page.extra)
    if source.positions is None and literal == visible and not page.operators:
        yield _Reading(visible)
        return
    yield page.reading(source)
    yield from page.literal_readings(source, {visible})

    if not page.operators:
        return
    # "0 <i !=x>See <i> note</i>" may contain a wrapper and a literal
    # "i note". Try the wrapper reading only before prose. Reinterpreting
    # "0<i != j>0" too would put a later formatted credit inside that i.
    offsets = list(accumulate(map(len, page.text), initial=0))
    wrappers = {
        pos for pos, index in page.operators.items() if _PROSE.match(visible, offsets[index])
    }
    if wrappers:
        markup = _Page(relative, field)
        markup.wrappers = wrappers
        markup.feed(field)
        markup.close()
        # Only the literal reading can gain words. Keep the original
        # attributes so a comparison operand retains its credit.
        yield from markup.literal_readings(source, {visible, literal})


def _decoded(readings: Iterable[_Reading], extra: list[str]) -> Iterator[_Reading]:
    # Decoded inline tags still contribute text, but are not live review controls.
    for reading in readings:
        if "<" in reading.value and ">" in reading.value:
            yield from _parts(reading, None, extra)
        else:
            yield reading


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
        self.title_windows = {window for title in self.titles for window in _windows(title)}

    def _matches(self, reading: _Reading) -> Iterator[tuple[str, tuple[int, ...], bool]]:
        words = _words(reading.value)
        text = "".join(words)
        hits = set()
        for window in _windows(text):
            if window not in self.passages:
                continue
            if window not in self.title_windows:
                # No reading can credit this passage. Stop before searching
                # the whole field again for each window of a pasted article.
                yield window, (), False
                return
            hits.add(window)
        hits.update(s for s in self.short if s in text)
        if not hits:
            return
        positions = reading.compact_positions(text)

        # Exempt only hits wholly inside an occurrence of a credited title.
        # Replacing title strings would also break longer evidence matches.
        credits = [(i, i + len(title)) for title in self.titles for i in _positions(text, title)]
        boundaries = set(accumulate(map(len, words), initial=0))
        for hit in hits:
            for start in _positions(text, hit):
                end = start + len(hit)
                credited = any(lo <= start and end <= hi for lo, hi in credits)
                # A stripped tag can join a word to a preceding digit. Check
                # short uncredited hits at word boundaries only.
                whole_words = start in boundaries and end in boundaries
                if not credited and len(hit) < _MIN_FRAGMENT and not whole_words:
                    continue
                yield hit, tuple(positions[start:end]), credited

    def _check_readings(self, readings: Iterable[_Reading], relative: str) -> None:
        credited = set()
        uncredited = set()
        for reading in readings:
            part = reading.value
            if _CACHE_PATH.search(part) or ("&" in part and _CACHE_PATH.search(unescape(part))):
                raise ValueError(f"Private cache path in Pages: {relative}")
            for hit, positions, covered in self._matches(reading):
                if not positions or -1 in positions:
                    if not covered:
                        raise ValueError(f"Private source text in Pages: {relative}")
                    continue
                # An identical phrase at another location, or spanning two
                # different credits, cannot borrow this occurrence's credit.
                (credited if covered else uncredited).add((hit, positions))
        if uncredited - credited:
            raise ValueError(f"Private source text in Pages: {relative}")

    def check(self, path: Path, relative: str) -> None:
        raw = path.read_text(encoding="utf-8")
        fields = _search_fields(raw) if relative == _SEARCH else (raw,)
        for field in fields:
            extra: list[str] = []
            nested_extra: list[str] = []

            readings = _parts(_Reading(field), relative, extra)
            self._check_readings(_decoded(readings, nested_extra), relative)
            for part in extra:
                self._check_readings(_decoded([_Reading(part)], nested_extra), relative)
            for part in nested_extra:
                self._check_readings([_Reading(part)], relative)
