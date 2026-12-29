"""Test the GENCODE overlap decision using synthetic metadata for #148, 2026-12-29 UTC."""

import gzip
import hashlib
import json

import pytest

from scripts.adhoc import verify_gencode as reference
from scripts.adhoc import verify_polya as pilot
from scripts.adhoc.verify_ornament import annotation_digest

OTHER = "ENST00000000001.1"
SITE = f"{pilot.TARGET}\t28\t29\tchr1\t141474\t141475\t-\tpolya_site"
SIGNAL = f"{pilot.TARGET}\t21\t26\tchr1\t141477\t141482\t-\tpolya_signal"


def model(name=pilot.TARGET, start=141473):
    return {
        "name": name,
        "chrom": "chr1",
        "strand": "-",
        "txStart": start,
        "txEnd": 141510,
        "exonCount": 2,
        "exonStarts": f"{start},141500,",
        "exonEnds": "141492,141510,",
    }


def features():
    return [
        {
            "chrom": "chr1",
            "strand": "-",
            "name": identifier,
            "name2": label,
            "txStart": start,
            "txEnd": end,
            "exonCount": 1,
            "exonStarts": f"{start},",
            "exonEnds": f"{end},",
        }
        for identifier, label, start, end in reference.CONTROL
    ]


def table(*lines):
    return gzip.compress(("\n".join(lines) + "\n").encode())


def response(query, rows):
    track, chrom, start, end = query
    return {
        "downloadTime": "2026:01:01T00:00:00Z",
        "downloadTimeStamp": 1767225600,
        "dataTimeStamp": 1767225599,
        "genome": "hg38",
        "track": track,
        "trackType": "genePred",
        "chrom": chrom,
        "start": start,
        "end": end,
        "itemsReturned": len(rows),
        track: rows,
    }


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    for name, data in [("_README.TXT", b"guide"), (pilot.TABLE, table(SITE, SIGNAL))]:
        (tmp_path / name).write_bytes(data)
        monkeypatch.setitem(pilot.PINS, name, ("2026-01-01T00:00:00Z", hashlib.sha256(data).hexdigest()))
    control = response(reference.QUERIES["control50"], features())
    (tmp_path / "control50.json").write_text(json.dumps(control))
    monkeypatch.setitem(reference.DIGESTS, "control50", annotation_digest(control))
    models = response(pilot.QUERY, [model(OTHER, 141470), model()])
    (tmp_path / "transcripts.json").write_text(json.dumps(models))
    monkeypatch.setattr(pilot, "MODEL_DIGEST", annotation_digest(models))
    return tmp_path


def test_only_catalogue_overlap(inputs):
    result = pilot.run(inputs)
    assert result["transcript"] == "ENST00000484859.1"
    assert result["models_in_window"] == 2
    assert result["spliced_bases"] == 29
    assert result["features"] == [
        {
            "ucsc_feature": "383461",
            "type": "polya_site",
            "genomic_1based_closed": [141474, 141475],
            "transcript_1based_closed": [28, 29],
        },
        {
            "ucsc_feature": "383462",
            "type": "polya_signal",
            "genomic_1based_closed": [141477, 141482],
            "transcript_1based_closed": [21, 26],
        },
    ]
    assert result["attribution"] == "GENCODE metadata overlap with the annotated transcript end"
    assert result["isoform_specific_cleavage"] == "unresolved"
    assert result["sequence_match"] == "unassessed"
    assert not (inputs / "assessment.json").exists()


def test_documented_minus_strand_projection(inputs, monkeypatch):
    row = model() | {
        "txEnd": 149707,
        "exonStarts": "141473,146385,",
        "exonEnds": "143011,149707,",
    }
    models = response(pilot.QUERY, [row])
    (inputs / "transcripts.json").write_text(json.dumps(models))
    monkeypatch.setattr(pilot, "MODEL_DIGEST", annotation_digest(models))
    archive = table(
        f"{pilot.TARGET}\t4859\t4860\tchr1\t141474\t141475\t-\tpolya_site",
        f"{pilot.TARGET}\t4852\t4857\tchr1\t141477\t141482\t-\tpolya_signal",
    )
    (inputs / pilot.TABLE).write_bytes(archive)
    digest = hashlib.sha256(archive).hexdigest()
    monkeypatch.setitem(pilot.PINS, pilot.TABLE, ("2026-01-01T00:00:00Z", digest))
    pilot.run(inputs, apply=True)
    saved = json.loads((inputs / "assessment.json").read_text())
    assert saved["exons_genomic_0based_half_open"] == [[141473, 143011], [146385, 149707]]
    assert saved["spliced_bases"] == 4860
    assert {f["type"]: f["transcript_1based_closed"] for f in saved["features"]} == {
        "polya_site": [4859, 4860],
        "polya_signal": [4852, 4857],
    }


def test_an_endpoint_inside_the_site_does_not_share_the_exact_boundary():
    rows = [model(), model(OTHER, 141474)]
    assert pilot.select_model(rows) == [(141473, 141492), (141500, 141510)]


def test_explicit_write_once(inputs, monkeypatch, capsys):
    path = inputs / "assessment.json"
    monkeypatch.setattr(pilot, "PILOT", inputs)
    pilot.main([])
    preview = capsys.readouterr().out
    with pytest.raises(SystemExit) as error:
        pilot.main(["--app"])
    assert error.value.code == 2
    assert not path.exists()
    pilot.main(["--apply"])
    assert path.read_text() == preview
    assert path.stat().st_mode & 0o777 == 0o600
    inode = path.stat().st_ino
    pilot.main(["--apply"])
    assert path.stat().st_ino == inode
    path.write_text("prior")
    with pytest.raises(ValueError, match="conflicting observation"):
        pilot.main(["--apply"])
    assert path.read_text() == "prior"


@pytest.mark.parametrize("name", ["_README.TXT", pilot.TABLE, "control50.json", "transcripts.json"])
def test_source_drift(inputs, name):
    path = inputs / name
    raw = path.read_bytes()
    path.unlink()
    with pytest.raises(FileNotFoundError):
        pilot.run(inputs, apply=True)
    if name.endswith(".json"):
        path.write_text(json.dumps(json.loads(raw) | {"genome": "other"}))
        error = "Unexpected annotation digest"
    else:
        path.write_bytes(raw + b"!")
        error = "Check SHA-256"
    with pytest.raises(ValueError, match=error):
        pilot.run(inputs, apply=True)
    assert not (inputs / "assessment.json").exists()


@pytest.mark.parametrize(
    ("rows", "error"),
    [
        ([SITE], "Missing GENCODE"),
        ([SIGNAL, SITE, SITE], "duplicate transcript"),
        ([SITE, SIGNAL, SITE.replace("28", "27")], "duplicate transcript"),
        ([SITE, SIGNAL, SIGNAL.replace(pilot.TARGET, OTHER)], "linked to another"),
        ([SITE, SIGNAL.replace(pilot.TARGET, pilot.TARGET[:-1] + "2")], "linked to another"),
        ([SITE, SIGNAL.replace(pilot.TARGET, pilot.TARGET[:-2])], "linked to another"),
        ([SITE, SIGNAL.replace("141477", "141476")], "Unexpected or duplicate"),
        ([SITE, SIGNAL.replace("21", "20")], "coordinates disagree"),
        ([SITE, SIGNAL.replace("polya_signal", "pseudo_polya")], "Unexpected or duplicate"),
        ([SITE, SIGNAL.replace("-", "+")], "Unexpected or duplicate"),
        ([SITE, SIGNAL, "bad"], "eight GENCODE"),
    ],
)
def test_ambiguous_or_inconsistent_metadata(inputs, monkeypatch, rows, error):
    raw = table(*rows)
    (inputs / pilot.TABLE).write_bytes(raw)
    monkeypatch.setitem(pilot.PINS, pilot.TABLE, ("2026-01-01T00:00:00Z", hashlib.sha256(raw).hexdigest()))
    with pytest.raises(ValueError, match=error):
        pilot.run(inputs, apply=True)
    assert not (inputs / "assessment.json").exists()


@pytest.mark.parametrize(
    ("rows", "message"),
    [
        ([model(OTHER)], "Missing, changed"),
        ([model(), model(OTHER)], "ambiguous terminal"),
        ([model(), model()], "Repeated transcript"),
        ([model(pilot.TARGET[:-1] + "2")], "Missing, changed"),
        ([model(pilot.TARGET[:-2])], "Require a versioned"),
        ([model(start=141474)], "Missing, changed"),
        ([model() | {"strand": "+"}], "chromosome and strand"),
        ([model() | {"exonCount": True}], "Invalid transcript"),
        ([model() | {"exonStarts": ""}], "Malformed exon"),
        ([model() | {"exonEnds": "141492,"}], "Check exon count"),
        ([model() | {"exonStarts": "141473,141490,"}], "Check exon boundaries"),
        ([model() | {"exonStarts": "141473,141492,"}], "Check exon boundaries"),
        ([model() | {"txEnd": 141511}], "Check exon boundaries"),
    ],
)
def test_model_selection(rows, message):
    with pytest.raises(ValueError, match=message):
        pilot.select_model(rows)


def test_projection_checks_entire_feature_and_preceding_length():
    raw = table(SITE, SIGNAL)
    with pytest.raises(ValueError, match="outside the terminal exon"):
        pilot.check_links(raw, features(), [(141473, 141481), (141500, 141521)])
    with pytest.raises(ValueError, match="coordinates disagree"):
        pilot.check_links(raw, features(), [(141473, 141492), (141500, 141511)])
