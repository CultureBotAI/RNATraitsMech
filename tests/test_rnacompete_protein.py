"""Synthetic #214 workbook, reference and private-output checks, 2026-12-29 UTC."""

import hashlib
import io
import json
from zipfile import ZipFile

import pytest

from scripts.adhoc import verify_rnacompete_protein as pilot

SEGMENT = "L" + "A" * 167 + "R"
REFERENCE = "M" * 68 + SEGMENT + "Y" * 160
EXPERIMENT = "RNCMPT00168"
COLUMNS = (
    "Motif_ID", "Gene_systematic_ID", "Protein_name", "Species", "Group", "Domains",
    "Construct_AA_seq", "Construct_type", "Plasmid_ID", "Hyb_ID", "Source", "Source_reference",
    "RNAcompete_logo",
)
MATERIAL = [
    EXPERIMENT, "ENSG00000078328", "RBFOX1", "Homo_sapiens", "Animal", "RRM", SEGMENT, "RBR",
    "pTH8136", "638", "Hughes Lab", "This study",
]


def workbook(*, replace=None, edit=None):
    strings = []

    def cell(address, text):
        if replace and address == replace[0]:
            text = replace[1]
        strings.append(text)
        if address == "J145":
            return f'<c r="{address}"><v>{text}</v></c>'
        value = f'<c r="{address}" t="s"><v>{len(strings) - 1}</v></c>'
        return edit(value) if address == "G145" and edit else value

    rows = []
    for n in range(1, 246):
        data = {1: COLUMNS, 145: MATERIAL}.get(n, ["other"])
        cells = "".join(cell(f"{chr(65 + k)}{n}", v) for k, v in enumerate(data))
        rows.append(f'<row r="{n}">{cells}</row>')
    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    sheet = f'<worksheet xmlns="{ns}"><sheetData>{"".join(rows)}</sheetData></worksheet>'
    items = "".join(f"<si><t>{s}</t></si>" for s in strings)
    data = io.BytesIO()
    with ZipFile(data, "w") as book:
        book.writestr("xl/worksheets/sheet2.xml", sheet)
        book.writestr("xl/sharedStrings.xml", f'<sst xmlns="{ns}">{items}</sst>')
    return data.getvalue()


def reference():
    products = [{"isoformIds": ["Q9NWB1-1"], "isoformSequenceStatus": "Displayed"}]
    features = []
    for i, ids in enumerate([["a", "c"], ["b"], ["a", "c", "e"], ["a", "c", "d"]], 2):
        products.append({
            "isoformIds": [f"Q9NWB1-{i}"], "isoformSequenceStatus": "Described", "sequenceIds": ids
        })
    locations = [(1, 9), (226, 253), (302, 310), (332, 397), (358, 383)]
    for key, (start, end) in zip("abcde", locations, strict=True):
        features.append({
            "type": "Alternative sequence", "featureId": key,
            "location": {"start": {"modifier": "EXACT", "value": start},
                         "end": {"modifier": "EXACT", "value": end}},
        })
    return {
        "primaryAccession": "Q9NWB1", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "entryAudit": {"entryVersion": 200, "sequenceVersion": 2},
        "genes": [{"geneName": {"value": "RBFOX1"}}], "organism": {"taxonId": 9606},
        "sequence": {"value": REFERENCE, "length": 397},
        "comments": [{"commentType": "ALTERNATIVE PRODUCTS", "isoforms": products}],
        "features": features,
    }


@pytest.mark.parametrize("coord", ["A1", "G1", "H1", *(f"{c}145" for c in "ABCDEFGHIJKL")])
def test_material_and_header(coord):
    with pytest.raises(ValueError):
        pilot.insert(workbook(replace=(coord, "0")))


@pytest.mark.parametrize("change", [
    ("A244", EXPERIMENT), ("G145", SEGMENT[:-1]), ("G145", SEGMENT + "M"),
    ("G145", "X" * 169), ("G145", SEGMENT.lower()), ("G145", SEGMENT + " "),
])
def test_conflicting_or_malformed_data(change):
    with pytest.raises(ValueError):
        pilot.insert(workbook(replace=change))


@pytest.mark.parametrize("edit", [
    lambda _: '<c r="G145" t="s"><v/></c>',
    lambda cell: cell * 2, lambda _: "", lambda cell: cell.replace("<v>", "<f>1</f><v>"),
    lambda cell: cell.replace("<v>", "<v>-"), lambda cell: cell.replace("<v>", "<v>999"),
    lambda cell: cell.replace('t="s"', 't="str"'),
])
def test_nonliteral_cells(edit):
    with pytest.raises(ValueError):
        pilot.insert(workbook(edit=edit))


@pytest.mark.parametrize("seq", [
    "Y" * 397, "M" * 69 + SEGMENT + "Y" * 159, SEGMENT * 2 + "M" * 59,
    REFERENCE.replace(SEGMENT, "M" + SEGMENT[1:]), REFERENCE.replace(SEGMENT, SEGMENT[:-1] + "M"),
])
def test_require_complete_unique_match(seq):
    entry = reference()
    entry["sequence"]["value"] = seq
    with pytest.raises(ValueError):
        pilot.comparison(entry, SEGMENT)


def test_overlapping_matches_at_the_expected_start():
    entry = reference()
    entry["sequence"]["value"] = "M" * 68 + "A" * 169 + "Y" * 160
    assert pilot.comparison(entry, "A" * 169)["reference_span"] == [69, 237]
    entry["sequence"]["value"] = "M" * 68 + "A" * 170 + "Y" * 159
    with pytest.raises(ValueError, match="unique complete match"):
        pilot.comparison(entry, "A" * 169)


@pytest.mark.parametrize("status", ["Not described", "External"])
def test_unhandled_extra_product(status):
    entry = reference()
    entry["comments"][0]["isoforms"].append({"isoformIds": ["other"], "isoformSequenceStatus": status})
    with pytest.raises(ValueError, match="product status"):
        pilot.comparison(entry, SEGMENT)


@pytest.mark.parametrize("mutation", [
    lambda e: e["entryAudit"].update(sequenceVersion=3),
    lambda e: e["features"][0]["location"]["end"].update(value=69),
    lambda e: e["features"][1]["location"]["start"].update(value=238),
    lambda e: e["features"][1]["location"]["start"].update(value=237),
    lambda e: e["comments"][0]["isoforms"][2]["sequenceIds"].append("a"),
    lambda e: e["features"][0]["location"]["end"].update(modifier="UNKNOWN"),
    lambda e: e["features"].pop(),
    lambda e: e["features"].append(e["features"][0]),
    lambda e: e["comments"][0]["isoforms"].pop(),
    lambda e: e["comments"][0]["isoforms"][2].update(sequenceIds=[]),
])
def test_recheck_isoforms_and_version(mutation):
    entry = reference()
    mutation(entry)
    with pytest.raises(ValueError):
        pilot.comparison(entry, SEGMENT)


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    folder = tmp_path / "private"
    folder.mkdir(mode=0o700)
    (folder / pilot.BOOK).write_bytes(workbook())
    (folder / pilot.uniprot.UNIPROT).write_text(json.dumps(reference()))
    label = "RNCMPT00168 / RBFOX1 (Species:Hs)"
    (folder / pilot.attract.REPORT).write_text(
        f"<title>{label}</title><h1>RNAcompete results for {label}</h1>"
    )
    rows = ["\t".join(pilot.attract.HEADER)]
    for i in range(4):
        rows.append(
            f"RBFOX1\tENSG00000078328\tno\tHomo_sapiens\tdummy-{i}\t7\tRNAcompete\tC\t23846655"
            "\tRNAcompete\tRRM\tM159_0.6\tunused"
        )
    with ZipFile(folder / pilot.attract.ARCHIVE, "w") as archive:
        archive.writestr("README.txt", "synthetic")
        archive.writestr("ATtRACT_db.txt", "\n".join(rows))
        archive.writestr("pwm.txt", ">M159_0.6\t7\n" + "1\t2\t3\t4\n" * 7)
    for pins in (pilot.DIGESTS, pilot.attract.DIGESTS):
        for name in pins:
            path = folder / name
            path.chmod(0o600)
            monkeypatch.setitem(pins, name, hashlib.sha256(path.read_bytes()).hexdigest())
    monkeypatch.setattr(pilot, "DIRECTORY", folder)
    return folder


def test_one_private_result(inputs, capsys):
    output = inputs / "assessment.json"
    pilot.main([])
    preview = capsys.readouterr().out
    assert not output.exists()
    assert SEGMENT not in preview and "2ERR" not in preview
    data = json.loads(preview)
    study = data["study"]
    assert study["experiment_checked_by_study_and_protein"] == EXPERIMENT
    assert study["attract_matrix"] == "M159_0.6" and study["motif_rows"] == 4
    assert study["primary_pmids"] == ["23846655"] and study["gene"] == "ENSG00000078328"
    assert study["evidence_scope"] == "in vitro preference" and study["transcript_binding"] == "unresolved"
    assert study["sha256"] == pilot.attract.DIGESTS and data["source_sha256"] == pilot.DIGESTS
    assert data["reference"] == {
        "accession": "UniProtKB:Q9NWB1", "displayed": "Q9NWB1-1", "release": "2026_04",
        "entry_version": 200, "sequence_version": 2, "length": 397, "taxon": "NCBITaxon:9606",
        "sequence_sha256": hashlib.sha256(REFERENCE.encode()).hexdigest(),
        "reference_span": [69, 237], "coordinates": "one-based inclusive", "matched_residues": 169,
        "alternative_change_spans": {
            "Q9NWB1-2": [[1, 9], [302, 310]], "Q9NWB1-3": [[226, 253]],
            "Q9NWB1-4": [[1, 9], [302, 310], [358, 383]], "Q9NWB1-5": [[1, 9], [302, 310], [332, 397]],
        },
        "alternative_change_overlaps_span": {
            "Q9NWB1-2": False, "Q9NWB1-3": True, "Q9NWB1-4": False, "Q9NWB1-5": False,
        },
    }
    assert data["material"] == {
        "experiment": EXPERIMENT, "sheet": "Master List--Plasmid Info", "row": 145,
        "field": "Construct_AA_seq", "type": "RBR", "plasmid_id": "pTH8136", "hybridization_id": 638,
        "insert_length": 169, "insert_sha256": hashlib.sha256(SEGMENT.encode()).hexdigest(),
        "expression_tag": "outside insert comparison, boundaries unresolved",
        "assayed_isoform": None, "paralog_specificity": "unassessed",
    }
    pilot.main(["--apply"])
    inode = output.stat().st_ino
    pilot.main(["--apply"])
    assert output.read_text() == preview and output.stat().st_ino == inode
    assert output.stat().st_mode & 0o777 == 0o600
    output.write_text("conflict")
    with pytest.raises(ValueError, match="conflict"):
        pilot.main(["--apply"])
    assert output.read_text() == "conflict"


def test_wrong_study_report_stops_before_save(inputs, monkeypatch):
    path = inputs / pilot.attract.REPORT
    path.write_text(path.read_text().replace("Hs", "Mm"))
    monkeypatch.setitem(pilot.attract.DIGESTS, path.name, hashlib.sha256(path.read_bytes()).hexdigest())
    with pytest.raises(ValueError, match="species"):
        pilot.main(["--apply"])
    assert not (inputs / "assessment.json").exists()


@pytest.mark.parametrize("name", [*pilot.DIGESTS, *pilot.attract.DIGESTS])
def test_reject_new_bytes(inputs, name):
    (inputs / name).write_bytes(b"unverified")
    with pytest.raises(ValueError, match="SHA-256"):
        pilot.run(inputs, apply=True)
    assert not (inputs / "assessment.json").exists()


@pytest.mark.parametrize("name", [*pilot.DIGESTS, *pilot.attract.DIGESTS, "assessment.json"])
def test_reject_redirected_file(inputs, name):
    path = inputs / name
    path.unlink(missing_ok=True)
    path.symlink_to(inputs / "missing")
    with pytest.raises(ValueError, match="private regular file"):
        pilot.run(inputs, apply=True)
    assert not (inputs / "missing").exists()


def test_no_abbreviated_write_flag(inputs):
    with pytest.raises(SystemExit):
        pilot.main(["--app"])
    assert not (inputs / "assessment.json").exists()
