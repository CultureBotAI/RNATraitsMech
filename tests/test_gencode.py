"""Test the private GENCODE comparison using synthetic UCSC metadata for #147, 2026-12-29 UTC."""

import json

import pytest

from scripts.adhoc import verify_gencode as pilot


def control_row(identifier, label, start, end):
    return {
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


def model(identifier, end):
    return {
        "chrom": "chrX",
        "strand": "-",
        "name": identifier,
        "name2": "TSPAN6",
        "txStart": 100629800,
        "txEnd": end,
        "cdsStart": 100629813,
        "cdsEnd": 100630010,
        "exonCount": 2,
        "exonStarts": "100629800,100630000,",
        "exonEnds": f"100629820,{end},",
    }


def response(key):
    track, chrom, start, end = pilot.QUERIES[key]
    rows = []
    if key in pilot.VERSIONS:
        first, second = pilot.VERSIONS[key]
        rows = [model(first, 100630080), model(second, 100630090)]
    if key == "control50":
        rows = [control_row(*fields) for fields in pilot.CONTROL]
    data = {
        "genome": "hg38",
        "chrom": chrom,
        "start": start,
        "end": end,
        "track": track,
        "trackType": "genePred",
        "downloadTime": "2026:01:01T00:00:00Z",
        "downloadTimeStamp": 1767225600,
        "dataTimeStamp": 1767225599,
        track: rows,
    }
    if rows:
        data["itemsReturned"] = len(rows)
    return data


def stage(directory, monkeypatch, key, data):
    monkeypatch.setitem(pilot.DIGESTS, key, pilot.annotation_digest(data))
    (directory / f"{key}.json").write_text(json.dumps(data))


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    for key in pilot.QUERIES:
        stage(tmp_path, monkeypatch, key, response(key))
    return tmp_path


def reject(directory, message):
    with pytest.raises(ValueError, match=message):
        pilot.run(directory, apply=True)
    assert not (directory / "assessment.json").exists()


def test_cli_and_conflict(inputs, monkeypatch, capsys):
    monkeypatch.setattr(pilot, "PILOT", inputs)
    path = inputs / "assessment.json"
    pilot.main([])
    preview = capsys.readouterr().out
    assert json.loads(preview) == pilot.run(inputs)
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
    path.write_text("keep")
    with pytest.raises(ValueError, match="conflicting observation"):
        pilot.main(["--apply"])
    assert path.read_text() == "keep"


@pytest.mark.parametrize("key", sorted(pilot.QUERIES))
def test_missing_and_changed(inputs, key):
    path = inputs / f"{key}.json"
    data = json.loads(path.read_bytes())
    path.unlink()
    with pytest.raises(FileNotFoundError):
        pilot.run(inputs, apply=True)
    assert not (inputs / "assessment.json").exists()
    data["dataTimeStamp"] = 42
    path.write_text(json.dumps(data))
    reject(inputs, f"Unexpected annotation digest for {key}")


def test_duplicate_key(inputs):
    path = inputs / "polya50.json"
    original = path.read_text()
    duplicate = '{"track":"other",' + original[1:]
    assert json.loads(duplicate) == json.loads(original)
    path.write_text(duplicate)
    reject(inputs, "Duplicate UCSC response key")


@pytest.mark.parametrize(
    ("field", "value", "error"),
    [
        ("genome", "hg19", "Check UCSC query"),
        ("track", "wgEncodeGencodePolyaV31", "Check UCSC query"),
        ("trackType", "bed", "Check UCSC query"),
        ("chrom", "chr1", "Check UCSC query"),
        ("start", 100626001, "Check UCSC query"),
        ("end", 100638000.0, "Check UCSC query"),
        ("dataTimeStamp", True, "Invalid UCSC data timestamp"),
        ("itemsReturned", False, "Check item count"),
        ("itemsReturned", 1, "Check item count"),
        ("downloadTimeStamp", 1767225601, "Inconsistent UCSC"),
        ("downloadTimeStamp", True, "Missing or invalid UCSC"),
        (pilot.POLYA, None, "Missing or invalid track"),
        (pilot.POLYA, [{}], "Check item count"),
    ],
)
def test_empty_query_envelope(inputs, monkeypatch, field, value, error):
    stage(inputs, monkeypatch, "polya50", response("polya50") | {field: value})
    reject(inputs, error)


def test_missing_array_is_not_empty(inputs, monkeypatch):
    data = response("polya50")
    del data[pilot.POLYA]
    stage(inputs, monkeypatch, "polya50", data)
    reject(inputs, "Missing or invalid track")


def test_new_feature_requires_review(inputs, monkeypatch):
    data = response("polya50")
    data[pilot.POLYA] = [{"chrom": "chrX"}]
    data["itemsReturned"] = 1
    stage(inputs, monkeypatch, "polya50", data)
    reject(inputs, "Review new PolyA")


@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("name", "unknown", "Check PolyA sample"),
        ("name2", "polyA_site", "Check PolyA sample"),
        ("strand", "+", "Check PolyA control"),
        ("txEnd", 134963, "Check PolyA control"),
        ("exonCount", True, "Check PolyA control"),
    ],
)
def test_positive_control(inputs, monkeypatch, field, value, message):
    data = response("control50")
    data[pilot.POLYA][0][field] = value
    stage(inputs, monkeypatch, "control50", data)
    reject(inputs, message)


def test_minus_strand_versions_and_boundaries(inputs, monkeypatch):
    current = response("comp50")
    rows = current[current["track"]]
    rows.reverse()
    rows[0]["txStart"] += 1
    rows[0]["exonStarts"] = "100629801,100630000,"
    stage(inputs, monkeypatch, "comp50", current)
    result = pilot.run(inputs)
    first, second = result["comparisons"]
    assert first["same_exon_intervals"]
    assert not first["only_three_prime_exon_boundary_changed"]
    assert first["spliced_length_change"] == 0
    assert first["release_31"]["transcript"] == "ENST00000373020.8"
    assert first["release_50"]["transcript"] == "ENST00000373020.9"
    assert not second["same_exon_intervals"]
    assert second["only_three_prime_exon_boundary_changed"]
    assert second["spliced_length_change"] == -1
    assert second["release_31"]["spliced_length"] == 110
    assert second["release_50"] == {
        "transcript": pilot.VERSIONS["comp50"][1],
        "exons": 2,
        "spliced_length": 109,
        "five_prime_base_1based": 100630090,
        "three_prime_base_1based": 100629802,
    }
    assert result["polya_v50"] == {
        "window_0based_half_open": ["chrX", 100626000, 100638000],
        "rows_returned": 0,
        "control_labels": ["pseudo_polyA", "polyA_site", "polyA_signal"],
        "transcript_attribution": "unresolved",
    }


def test_fresh_response_preserves_annotation_and_records_new_bytes(inputs):
    path = inputs / "comp50.json"
    before = pilot.run(inputs)["sources"]["comp50"]
    data = json.loads(path.read_bytes())
    data.update(downloadTime="2026:01:01T00:00:01Z", downloadTimeStamp=1767225601)
    path.write_text(json.dumps(data))
    after = pilot.run(inputs)["sources"]["comp50"]
    assert before["annotation_sha256"] == after["annotation_sha256"]
    assert before["sha256"] != after["sha256"]
    assert after["downloaded_utc"] == "2026-01-01T00:00:01Z"


@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("name", "ENST00000373020.999", "Duplicate or unexpected version"),
        ("name", "unrelated", "Missing selected isoform"),
        ("name", 123, "Missing transcript identifier"),
        ("name2", "other", "Unexpected chromosome"),
        ("chrom", "chr1", "Unexpected chromosome"),
        ("strand", "+", "Unexpected chromosome"),
        ("txStart", 100629801, "Check coding transcript"),
        ("exonCount", 2.0, "Malformed genePred"),
        ("exonCount", 1, "Check coding transcript"),
        ("exonStarts", "", "Malformed genePred"),
        ("exonStarts", "100629800,100629819,", "Check coding transcript"),
        ("exonEnds", "100629820,", "zip"),
    ],
)
def test_wrong_model(inputs, monkeypatch, field, value, message):
    data = response("comp50")
    data[data["track"]][0][field] = value
    stage(inputs, monkeypatch, "comp50", data)
    reject(inputs, message)


@pytest.mark.parametrize("key", ["comp31", "comp50"])
@pytest.mark.parametrize("offset", [0, 1])
def test_duplicate_model(inputs, monkeypatch, key, offset):
    data = response(key)
    rows = data[data["track"]]
    rows.append(model(rows[0]["name"], rows[0]["txEnd"] + offset))
    data["itemsReturned"] += 1
    stage(inputs, monkeypatch, key, data)
    reject(inputs, "Duplicate or unexpected version")


def test_partial_model_coverage(inputs, monkeypatch):
    data = response("comp50")
    data[data["track"]][0] = model(pilot.VERSIONS["comp50"][0], 100638001)
    stage(inputs, monkeypatch, "comp50", data)
    reject(inputs, "Reassess coverage")


def test_download_predates_track_with_unchanged_annotation(inputs):
    path = inputs / "comp50.json"
    data = json.loads(path.read_bytes())
    data.update(downloadTime="2025:12:31T23:59:58Z", downloadTimeStamp=1767225598)
    assert pilot.annotation_digest(data) == pilot.DIGESTS["comp50"]
    path.write_text(json.dumps(data))
    reject(inputs, "Download predates track data for comp50")


def test_coordinated_control_shift(inputs, monkeypatch):
    data = response("control50")
    data[pilot.POLYA][0].update(txEnd=134963, exonEnds="134963,")
    stage(inputs, monkeypatch, "control50", data)
    reject(inputs, "Check PolyA sample IDs, labels and intervals")


def test_disjoint_reference_model(inputs, monkeypatch):
    data = response("comp31")
    data[data["track"]][0].update(txStart=100629811, exonStarts="100629811,100630000,")
    stage(inputs, monkeypatch, "comp31", data)
    reject(inputs, "Model outside the lookup")


@pytest.mark.parametrize(
    ("low", "internal", "high", "three_prime_only", "change"),
    [
        (100629799, 100629820, 100630080, True, 1),
        (100629800, 100629820, 100630081, False, 1),
        (100629799, 100629821, 100630080, False, 2),
        (100629799, 100629820, 100630081, False, 2),
    ],
)
def test_changes_at_other_boundaries(inputs, monkeypatch, low, internal, high, three_prime_only, change):
    data = response("comp50")
    data[data["track"]][0].update(
        txStart=low, txEnd=high, exonStarts=f"{low},100630000,", exonEnds=f"{internal},{high},"
    )
    stage(inputs, monkeypatch, "comp50", data)
    comparison = pilot.run(inputs)["comparisons"][0]
    assert not comparison["same_exon_intervals"]
    assert comparison["only_three_prime_exon_boundary_changed"] is three_prime_only
    assert comparison["spliced_length_change"] == change
