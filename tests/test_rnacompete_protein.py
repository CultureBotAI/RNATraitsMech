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
    for i, (start, end) in enumerate([(1, 68), (237, 253), (238, 310), (321, 397)], 2):
        products.append({
            "isoformIds": [f"Q9NWB1-{i}"], "isoformSequenceStatus": "Described", "sequenceIds": [str(i)]
        })
        features.append({
            "type": "Alternative sequence", "featureId": str(i),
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


@pytest.mark.parametrize("mutation", [
    lambda e: e["entryAudit"].update(sequenceVersion=3),
    lambda e: e["features"][0]["location"]["end"].update(value=69),
    lambda e: e["features"][1]["location"]["start"].update(value=238),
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
    for name in pilot.DIGESTS:
        path = folder / name
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(path.read_bytes()).hexdigest())
    for name in pilot.attract.DIGESTS:
        (folder / name).touch()
    for path in folder.iterdir():
        path.chmod(0o600)

    def study(directory, *, apply=False):
        assert directory == folder and not apply
        return {"evidence_scope": "in vitro preference", "transcript_binding": "unresolved"}

    monkeypatch.setattr(pilot.attract, "run", study)
    monkeypatch.setattr(pilot, "DIRECTORY", folder)
    return folder


def test_one_private_result(inputs, capsys):
    output = inputs / "assessment.json"
    pilot.main([])
    preview = capsys.readouterr().out
    assert not output.exists()
    assert SEGMENT not in preview and "2ERR" not in preview
    data = json.loads(preview)
    assert data["study"]["transcript_binding"] == "unresolved"
    assert data["reference"]["reference_span"] == [69, 237]
    assert data["reference"]["matched_residues"] == 169
    assert data["reference"]["alternative_change_overlaps_span"]["Q9NWB1-3"]
    assert data["material"]["assayed_isoform"] is None
    assert data["material"]["insert_sha256"] == hashlib.sha256(SEGMENT.encode()).hexdigest()
    assert data["material"]["experiment"] == EXPERIMENT
    pilot.main(["--apply"])
    inode = output.stat().st_ino
    pilot.main(["--apply"])
    assert output.read_text() == preview and output.stat().st_ino == inode
    assert output.stat().st_mode & 0o777 == 0o600
    output.write_text("conflict")
    with pytest.raises(ValueError, match="conflict"):
        pilot.main(["--apply"])
    assert output.read_text() == "conflict"


@pytest.mark.parametrize("name", pilot.DIGESTS)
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
