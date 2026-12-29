"""Synthetic oRNAment V1 checks for #111 and #112, 2026-12-29 UTC. No provider rows."""

import hashlib
import json

import pytest

from scripts.adhoc import query_ornament_v1 as lookup
from scripts.adhoc import verify_ornament as pilot
from scripts.adhoc import verify_ornament_origins as origins

FIRST = "ENST00000373020"
SECOND = "ENST00000612152"
POSITIONS = {FIRST: 14, SECOND: 24}
PAIR = (
    "transcript\tmotif\tposition\tscore\tunpaired_probability\tchrom\tstart\tend\n"
    f"{FIRST}\tA1CF (2)\t14\t0.420\t0.130\tchrX\t10\t16\n"
    f"{SECOND}\tA1CF (2)\t24\t0.420\t0.130\tchrX\t10\t16\n"
)


def model(name, last):
    return {
        "name": name, "name2": "TSPAN6", "chrom": "chrX", "strand": "-",
        "txStart": 0, "txEnd": last, "exonCount": 2, "cdsStart": 31, "cdsEnd": 38,
        "exonStarts": "0,30,", "exonEnds": f"20,{last},",
    }


@pytest.fixture
def data():
    return {
        "genome": "hg38", "track": pilot.TRACK, "trackType": "genePred", "chrom": "chrX",
        "start": 9, "end": 16, "itemsReturned": 2,
        "downloadTime": "2026:01:01T00:00:00Z", "downloadTimeStamp": 1767225600,
        pilot.TRACK: [model(SECOND + ".4", 50), model(FIRST + ".8", 40)],
    }


def test_both_origins_fit_the_same_two_negative_strand_isoforms(data):
    assert pilot.read_pair(PAIR) == (POSITIONS, 10, 16)
    # After the higher exon, ending at 16 (exclusive) leaves four bases.
    # Ending at 17 leaves three. Adding one to the transcript index compensates.
    assert pilot.check_origins(data, POSITIONS, 10, 16) == [[0, 1], [1, 0]]
    data[pilot.TRACK].reverse()
    assert pilot.check_origins(data, POSITIONS, 10, 16) == [[0, 1], [1, 0]]


@pytest.mark.parametrize(("old", "new"), [
    ("transcript\tmotif", "motif\ttranscript"), (FIRST, SECOND), (FIRST, FIRST + ".8"),
    ("A1CF (2)", "A1CF (1)"), ("\t14\t", "\t-1\t"), ("chrX", "chrY"),
    ("0.420", "NaN"), ("0.420", "1.001"), ("0.130", "inf"), ("0.130", ""),
    ("0.420", "0.130"), ("0.420", "0.421"), ("0.130", "0.131"),
    ("\t10\t16", "\t11\t17"), ("\t10\t", "\t\t"),
])
def test_tutorial_pair_conflicts(old, new):
    with pytest.raises(ValueError):
        pilot.read_pair(PAIR.replace(old, new, 1))


@pytest.mark.parametrize("text", [PAIR + PAIR, PAIR.replace("\t16\n", "\t17\n"), ""])
def test_pair_cardinality_and_width(text):
    with pytest.raises(ValueError):
        pilot.read_pair(text)


@pytest.mark.parametrize(("key", "value"), [
    ("track", "wgEncodeGencodeCompV32"), ("genome", "hg19"), ("trackType", "bed"),
    ("chrom", "chr1"), ("start", 10), ("end", 17), ("itemsReturned", 3),
])
def test_reference_scope(data, key, value):
    data[key] = value
    with pytest.raises(ValueError, match="query"):
        pilot.check_origins(data, POSITIONS, 10, 16)


@pytest.mark.parametrize(("key", "value"), [
    ("name", SECOND + ".5"), ("name", SECOND), ("name", FIRST + ".8"),
    ("name2", "another"), ("strand", "+"), ("chrom", "chrY"),
    ("exonCount", 3), ("exonStarts", "0,10,"), ("exonEnds", "20,"),
    ("exonEnds", "20,50"), ("exonEnds", "0,50,"), ("exonEnds", "16,50,"),
    ("txStart", 1), ("txEnd", 51), ("cdsStart", 16), ("cdsEnd", 31),
])
def test_isoform_or_exon_mismatch_stops_the_check(data, key, value):
    data[pilot.TRACK][0][key] = value
    with pytest.raises(ValueError):
        pilot.check_origins(data, POSITIONS, 10, 16)


@pytest.mark.parametrize("other", [23, 25, 14])
def test_never_resolve_on_a_position_change(data, other):
    with pytest.raises(ValueError, match="ambiguity"):
        pilot.check_origins(data, {FIRST: 14, SECOND: other}, 10, 16)


@pytest.fixture
def inputs(data, tmp_path, monkeypatch):
    for name, value in ((pilot.FIGURE, b"private image"), (pilot.PAIR, PAIR.encode())):
        (tmp_path / name).write_bytes(value)
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(value).hexdigest())
    (tmp_path / pilot.REFERENCE).write_text(json.dumps(data))
    monkeypatch.setattr(pilot, "ANNOTATION_SHA256", pilot.annotation_digest(data))
    return tmp_path


@pytest.mark.parametrize("name", [pilot.FIGURE, pilot.PAIR, pilot.REFERENCE])
@pytest.mark.parametrize("missing", [True, False])
def test_pins_or_missing_artifact_prevent_output(data, inputs, name, missing):
    path = inputs / name
    if missing:
        path.unlink()
    elif name == pilot.REFERENCE:
        data["dataTime"] = "changed"
        path.write_text(json.dumps(data))
    else:
        path.write_bytes(path.read_bytes().replace(b"0.420", b"0.130") + b"changed")
    with pytest.raises(FileNotFoundError if missing else ValueError):
        pilot.run(inputs, apply=True)
    assert not (inputs / "assessment.json").exists()


def test_only_the_response_clock_can_vary(data, inputs):
    path = inputs / pilot.REFERENCE
    before = pilot.run(inputs)
    data["downloadTimeStamp"] += 1
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="timestamps"):
        pilot.run(inputs)
    data["downloadTime"] = "2026:01:01T00:00:01Z"
    path.write_text(json.dumps(data))
    after = pilot.run(inputs)
    assert before.pop("sha256")[pilot.REFERENCE] != after.pop("sha256")[pilot.REFERENCE]
    assert before == after
    path.write_text('{"genome":"hg19",' + json.dumps(data)[1:])
    with pytest.raises(ValueError, match="Duplicate"):
        pilot.run(inputs)


@pytest.mark.parametrize(("time", "epoch"), [
    ("1970:01:01T00:00:00Z", False),
    ("2026:01:01T00:00:00Z", 1767225600.0),
    ("2026:1:1T0:0:0Z", 1767225600),
    ("2026:01:01T00:00:00Z", "1767225600"),
    (1767225600, 1767225600),
    (None, 1767225600),
    ("2026:01:01T00:00:00Z", None),
])
def test_reject_malformed_or_missing_clock_fields(data, inputs, time, epoch):
    for key, value in (("downloadTime", time), ("downloadTimeStamp", epoch)):
        if value is None:
            del data[key]
        else:
            data[key] = value
    (inputs / pilot.REFERENCE).write_text(json.dumps(data))
    with pytest.raises(ValueError):
        pilot.run(inputs, apply=True)
    assert not (inputs / "assessment.json").exists()


def test_save_only_private_summary_once(inputs):
    output = inputs / "assessment.json"
    result = pilot.run(inputs)
    assert not output.exists()
    assert result == {
        "source": "oRNAment V1 tutorial, human, Ensembl 97",
        "reference_track": "wgEncodeGencodeCompV31",
        "matched_transcripts": 2,
        "version_source": "GENCODE 31 cross-check only",
        "distinct_displayed_intervals": 1,
        "assumptions": {
            "genomic_endpoints": "inclusive",
            "span_nt": 7,
            "transcript_position": "first base in transcript order",
        },
        "compatible_origins_genomic_then_transcript": [[0, 1], [1, 0]],
        "coordinate_origin": "unresolved",
        "evidence": "prediction only",
        "experimental_binding": "unresolved",
        "sha256": {**pilot.DIGESTS, pilot.REFERENCE: hashlib.sha256(
            (inputs / pilot.REFERENCE).read_bytes()
        ).hexdigest()},
    }
    assert pilot.run(inputs, apply=True) == result
    assert output.stat().st_mode & 0o777 == 0o600
    inode = output.stat().st_ino
    assert pilot.run(inputs, apply=True) == result
    assert output.stat().st_ino == inode
    assert json.loads(output.read_bytes()) == result
    output.write_bytes(b"previous decision")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(inputs, apply=True)
    assert output.read_bytes() == b"previous decision"


def display():
    # Artificial chrX coordinates. Only the two anchor rows share a span.
    rows = [
        (FIRST, 10), (SECOND, 2), (FIRST, 3), (SECOND, 4), (FIRST, 5),
        (SECOND, 6), (FIRST, 7), (SECOND, 10), (FIRST, 8),
    ]
    text = origins.HEADER + "\n"
    for name, left in rows:
        position = (24 if name == FIRST else 34) - left
        text += f"{name}\t{position}\tchrX\t{left}\t{left + 6}\n"
    return text


def plus_model():
    return {
        "name": origins.CONTROL_ID + ".10", "name2": "GAPDH", "strand": "+",
        "chrom": "chr12", "txStart": 100, "txEnd": 200,
    }


@pytest.fixture
def followup(inputs, tmp_path, monkeypatch):
    directory = tmp_path / "112"
    directory.mkdir(mode=0o700)
    for filename in (pilot.PAIR, pilot.FIGURE, pilot.REFERENCE):
        (inputs / filename).chmod(0o600)
    overview = display().encode()
    (directory / origins.OVERVIEW).write_bytes(overview)
    monkeypatch.setattr(origins, "OVERVIEW_SHA256", hashlib.sha256(overview).hexdigest())
    data = {
        "genome": "hg38", "track": pilot.TRACK, "trackType": "genePred", "chrom": "chr12",
        "start": 100, "end": 200, "itemsReturned": 1, "dataTimeStamp": 123456789,
        "downloadTime": "2026:01:01T00:00:00Z", "downloadTimeStamp": 1767225600,
        pilot.TRACK: [plus_model()],
    }
    monkeypatch.setattr(origins, "CONTROL_QUERY", (pilot.TRACK, "chr12", 100, 200))
    monkeypatch.setattr(origins, "CONTROL_SHA256", pilot.annotation_digest(data))
    (directory / origins.CONTROL).write_text(json.dumps(data))
    for filename in (origins.OVERVIEW, origins.CONTROL):
        (directory / filename).chmod(0o600)
    return inputs, directory


def test_reference_alone_cannot_resolve_origins(followup):
    original, directory = followup
    previous = original / "assessment.json"
    previous.write_text("preserve")
    output = directory / "assessment.json"
    result = origins.run(original, directory)
    assert not output.exists()
    assert (result["display_rows"], result["distinct_displayed_intervals"]) == (9, 8)
    assert (result["minus_strand_transcripts"], result["plus_strand_display_rows_used"]) == (2, 0)
    assert result["prospective_plus_reference_only"] == origins.CONTROL_ID + ".10"
    assert result["compatible_origins_genomic_then_transcript"] == [[0, 1], [1, 0]]
    assert result["coordinate_origin"] == "unresolved" and result["site_mapping"] is False
    assert origins.run(original, directory, apply=True) == result
    assert json.loads(output.read_text()) == result and output.stat().st_mode & 0o777 == 0o600
    inode = output.stat().st_ino
    origins.run(original, directory, apply=True)
    assert output.stat().st_ino == inode and previous.read_text() == "preserve"
    output.write_text("conflict")
    with pytest.raises(ValueError, match="conflicting observation"):
        origins.run(original, directory, apply=True)
    assert output.read_text() == "conflict"


@pytest.mark.parametrize(("old", "new", "reason"), [
    ("position", "offset", "nine V1"), ("chrX", "chr1", "identifier"),
    (FIRST, "ENST00000000000", "identifier"), ("\t14\t", "\t15\t", "Rows 1 and 8"),
    ("\t24\t", "\t25\t", "Rows 1 and 8"), ("\t2\t8\n", "\t2\t9\n", "width"),
    ("\t32\t", "\t-1\t", "identifier"),
])
def test_overview_column_checks(old, new, reason):
    text = display()
    assert old in text
    with pytest.raises(ValueError, match=reason):
        origins.overview_rows(text.replace(old, new, 1), (POSITIONS, 10, 16))


def test_additional_rows_are_checked_independently(data):
    text = display()
    lines = text.splitlines()
    lines[2] = lines[3]
    with pytest.raises(ValueError, match="Repeated coordinate"):
        origins.overview_rows("\n".join(lines), (POSITIONS, 10, 16))
    assert text.count("\t32\t") == 1
    rows = origins.overview_rows(text.replace("\t32\t", "\t31\t"), (POSITIONS, 10, 16))
    with pytest.raises(ValueError, match="Reassess"):
        origins.compare(rows, data[pilot.TRACK])


def test_minus_orientation_and_inclusive_edges():
    blocks = [(0, 20), (30, 40)]
    assert origins.fits(blocks, 31, 14, 10, 16) == {(0, 1), (1, 0)}
    assert origins.fits(blocks, 31, 10, 14, 20) == {(1, 0)}
    assert origins.fits(blocks, 31, 24, 0, 6) == {(0, 1)}
    assert origins.fits(blocks, 15, 14, 10, 16) == set()
    assert origins.fits(blocks, 31, 14, 16, 22) == set()


@pytest.mark.parametrize(("key", "value"), [
    ("name", origins.CONTROL_ID + ".9"), ("strand", "-"), ("chrom", "chrX"),
    ("name2", "different"), ("txStart", 99), ("txEnd", 201),
])
def test_control_scope(followup, key, value):
    with pytest.raises(ValueError, match="GAPDH transcript"):
        origins.prospective_control([{**plus_model(), key: value}])


def test_missing_or_duplicate_control(followup):
    other = {**plus_model(), "name": origins.CONTROL_ID + ".9"}
    for rows in ([], [plus_model(), plus_model()], [other, plus_model()]):
        with pytest.raises(ValueError, match="unique GAPDH"):
            origins.prospective_control(rows)


@pytest.mark.parametrize("file", [origins.OVERVIEW, origins.CONTROL])
def test_followup_bytes_pinned(followup, file):
    original, directory = followup
    path = directory / file
    if file == origins.CONTROL:
        path.write_text(path.read_text().replace("GAPDH", "ABC"))
    else:
        path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="digest|SHA-256"):
        origins.run(original, directory, apply=True)
    assert not (directory / "assessment.json").exists()


@pytest.mark.parametrize("target", ["file", "output", "directory", "symlink", "parent"])
def test_origins_private_workspace(followup, target):
    original, directory = followup
    if target == "file":
        (original / pilot.FIGURE).chmod(0o644)
    elif target == "output":
        (directory / "assessment.json").symlink_to(original / "absent")
    elif target == "directory":
        directory.chmod(0o755)
    elif target == "symlink":
        link = original / "link"
        link.symlink_to(directory, target_is_directory=True)
        directory = link
    else:
        directory = directory / ".."
    with pytest.raises(ValueError, match="private|ancestors"):
        origins.run(original, directory, apply=True)
    assert not (directory / "assessment.json").exists() and not (original / "absent").exists()


def test_anchor_order_tracks_the_pair(monkeypatch):
    text = display()
    rows = text.splitlines()
    anchor = pilot.read_pair(PAIR)
    monkeypatch.setattr(pilot, "VERSIONS", dict(reversed(list(pilot.VERSIONS.items()))))
    assert len(origins.overview_rows(text, anchor)) == 9
    rows[1], rows[8] = rows[8], rows[1]
    with pytest.raises(ValueError, match="Rows 1 and 8"):
        origins.overview_rows("\n".join(rows), anchor)


@pytest.mark.parametrize("mode", [0o500, 0o770, 0o707])
def test_workspace_parent_write_access(followup, mode):
    original, directory = followup
    workspace = original / "workspace"
    workspace.mkdir(mode=0o700)
    directory = directory.rename(workspace / directory.name)
    before = workspace.stat().st_mode & 0o777
    try:
        workspace.chmod(mode)
        with pytest.raises(ValueError, match="owner-only write"):
            origins.run(original, directory, apply=True)
    finally:
        workspace.chmod(before)
    assert not (directory / "assessment.json").exists()


def test_workspace_owner(followup, monkeypatch):
    original, directory = followup
    other = original.parent.stat().st_uid + 1
    monkeypatch.setattr(origins.os, "getuid", lambda: other)
    with pytest.raises(ValueError, match="owned by you"):
        origins.run(original, directory, apply=True)
    assert not (directory / "assessment.json").exists()


def test_symlinked_workspace_parent(followup):
    original, directory = followup
    link = original / "link"
    link.symlink_to(directory.parent, target_is_directory=True)
    with pytest.raises(ValueError, match="ancestors"):
        origins.run(original, link / directory.name, apply=True)
    assert not (directory / "assessment.json").exists()


@pytest.mark.parametrize("flag", ["--c", "--check", "--f", "--fet", "--a", "--app"])
def test_prefixes_never_trigger_a_request_or_write(monkeypatch, flag):
    def fail(*args, **kwargs):
        pytest.fail("No side effects expected")

    monkeypatch.setattr(lookup, "query", fail)
    monkeypatch.setattr(origins, "run", fail)
    with pytest.raises(SystemExit) as failure:
        (origins if flag.startswith("--a") else lookup).main([flag])
    assert failure.value.code == 2


FORM_URL = "https://rnabiology.ircm.qc.ca/oRNAment/search_by_transcripts/"
FORM_PAGE = (
    b'<form method="POST" action="results/">'
    b'<input name="speciesRadio" value="Homo_sapiens">'
    b'<input name="StatusRadio" value="1">'
    b'<input name="IDtypeRadio" value="ENST">'
    b'<textarea name="search"></textarea>'
    b'<input name="csrfmiddlewaretoken" value="synthetic"></form>'
)


def test_public_lookup_form():
    assert lookup.form_token(FORM_PAGE) == "synthetic"
    for field in (b"results/", b"search", b"ENST", b"csrfmiddlewaretoken", b"Homo_sapiens", b"StatusRadio"):
        with pytest.raises(ValueError, match="form|choices"):
            lookup.form_token(FORM_PAGE.replace(field, b"changed"))


def response_page(content, status=200, media="text/html"):
    response = lookup.requests.Response()
    response.headers["Content-Type"] = media
    response.status_code = status
    response._content = content
    response._content_consumed = True
    return response


def test_content_type_and_size_limits():
    assert lookup.read_page(response_page(b"ok", media="Text/HTML ; charset=utf-8"), 2) == b"ok"
    with pytest.raises(ValueError, match="media type 'text/plain'"):
        lookup.read_page(response_page(b"ok", media="text/plain"), 2)
    with pytest.raises(ValueError, match="exceeds"):
        lookup.read_page(response_page(b"abc"), 2)


@pytest.mark.parametrize(("status", "body", "error"), [
    (403, b"denied", "HTTP 403"), (200, b"nothing", "did not include"), (200, b"ENST00000229239", None),
])
def test_status_only_query(monkeypatch, capsys, status, body, error):
    calls = []

    def request(session, method, url, **kwargs):
        calls.append((method, url))
        assert kwargs["allow_redirects"] is False and session.trust_env is False
        if method == "GET":
            return response_page(FORM_PAGE)
        assert kwargs["headers"]["Referer"] == FORM_URL
        assert kwargs["data"] == {
            "speciesRadio": "Homo_sapiens", "StatusRadio": "1", "IDtypeRadio": "ENST",
            "search": "ENST00000229239", "csrfmiddlewaretoken": "synthetic",
        }
        assert kwargs["data"]["search"] == origins.CONTROL_ID
        return response_page(body, status)

    monkeypatch.setattr(lookup.requests.Session, "request", request)
    lookup.main([])
    assert not calls
    lookup.main(["--check-form"])
    assert calls == [("GET", FORM_URL)]
    assert "Verify the release and results display separately" in capsys.readouterr().out
    if error:
        with pytest.raises(SystemExit, match=error):
            lookup.main(["--fetch"])
    else:
        lookup.main(["--fetch"])
        assert "Inspect the live table manually" in capsys.readouterr().out
    assert calls[1:] == [("GET", FORM_URL), ("POST", FORM_URL + "results/")]
