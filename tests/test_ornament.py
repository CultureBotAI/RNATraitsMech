"""Synthetic oRNAment V1 checks for #111, 2026-12-28 UTC. No provider rows."""

import hashlib
import json

import pytest

from scripts.adhoc import verify_ornament as pilot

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
