"""Synthetic ATtRACT citation and private output checks for #106, 2026-12-28 UTC."""

import hashlib
import json
from zipfile import ZipFile

import pytest

from scripts.adhoc import verify_attract as pilot

HEADER = (
    "Gene_name\tGene_id\tMutated\tOrganism\tMotif\tLen\tExperiment_description\t"
    "Database\tPubmed\tExperiment_description\tFamily\tMatrix_id\tScore"
)
ROW = [
    "RBFOX1", "ENSG00000078328", "no", "Homo_sapiens", "dummy-1", "7", "RNAcompete",
    "C", "23846655", "RNAcompete", "RRM", "M159_0.6", "unused**",
]
ROWS = ["\t".join(ROW).replace("dummy-1", f"dummy-{i}") for i in range(1, 5)]
TABLE = "\n".join([HEADER, *ROWS]) + "\n"
POSITION = "1\t2\t3\t4\n"
MATRIX = ">M159_0.6\t7\n" + POSITION * 7
TITLE = "RNCMPT00168 / RBFOX1 (Species:Hs)"
REPORT = f"<title>{TITLE}</title>\n<h1>RNAcompete results for {TITLE}</h1>"


@pytest.mark.parametrize(("index", "value"), [
    (0, "SFPQ"), (1, "different"), (2, "yes"), (3, "other"),
    (4, "short"), (4, "dummy-2"), (5, "6"), (6, "other"), (7, "S"),
    (8, "23846655,999"), (9, "other"), (10, "different"), (11, "M168_0.6"),
])
def test_conflict_in_one_row(index, value):
    row = ROW.copy()
    row[index] = value
    with pytest.raises(ValueError):
        pilot.check_table(TABLE.replace(ROWS[0], "\t".join(row)))


@pytest.mark.parametrize("table", [
    "",
    TABLE.replace("Gene_name\tGene_id", "Gene_id\tGene_name"),
    TABLE.replace("Experiment_description", "Experiment", 1),
    TABLE + "unrelated\tshort\n",
    TABLE + ROWS[0],
    TABLE.replace(ROWS[0] + "\n", ""),
    TABLE + ROWS[0].replace("M159_0.6", "other-matrix"),
])
def test_table_shape_and_ambiguity(table):
    with pytest.raises(ValueError):
        pilot.check_table(table)


@pytest.mark.parametrize(("index", "value"), [
    (1, "alternate-gene-id"), (7, "R"), (7, "C,S"),
    (8, "23846655,999"), (8, "999;23846655"), (8, "PMID:23846655"),
])
def test_another_matrix_for_the_same_study_requires_review(index, value):
    row = ROW.copy()
    row[11] = "other-matrix"
    row[index] = value
    with pytest.raises(ValueError, match="attribution"):
        pilot.check_table(TABLE + "\t".join(row))


def test_an_unrelated_study_is_outside_the_check():
    row = ROWS[0].replace("M159_0.6", "other-matrix").replace("23846655", "123846655")
    assert pilot.check_table(TABLE + row) == 4


def test_similar_numbers_do_not_identify_a_matrix():
    unrelated = ROWS[0].replace("M159_0.6", "M168_0.6").replace("RBFOX1", "SFPQ")
    unrelated = unrelated.replace("ENSG00000078328", "another")
    assert pilot.check_table(TABLE + unrelated) == 4
    other = MATRIX.replace("M159_0.6", "M168_0.6")
    pilot.check_matrix(MATRIX + other)
    with pytest.raises(ValueError):
        pilot.check_matrix(other)


@pytest.mark.parametrize("pwm", [
    "", MATRIX + MATRIX, MATRIX.replace("\t7\n", "\t6\n"),
    MATRIX + POSITION, MATRIX.replace(POSITION, "", 1),
    MATRIX.replace(POSITION, "1\t2\t3\n", 1),
    MATRIX.replace(POSITION, "1\t2\t3\t4\t5\n", 1),
    *(MATRIX.replace("1\t", value + "\t", 1) for value in ("NaN", "inf", "bad")),
])
def test_matrix_identity_and_dimensions(pwm):
    with pytest.raises(ValueError):
        pilot.check_matrix(pwm)


@pytest.mark.parametrize("html", [
    "", REPORT + REPORT, REPORT.replace("Hs", "Mm"), REPORT.replace("RBFOX1", "SFPQ", 1),
    f"<!--{REPORT}-->", REPORT + "<TITLE>wrong</TITLE>", REPORT + '<h1 class="x">wrong</h1>',
    REPORT.replace("</h1>", ""),
    REPORT.replace("RNCMPT00168", "RNCMPT00159"), REPORT.replace("RNAcompete", "other"),
])
def test_experiment_identity(html):
    with pytest.raises(ValueError):
        pilot.check_report(html)


def test_report_tag_attributes_and_case():
    pilot.check_report(REPORT.replace("<h1>", '<H1 class="report">').replace("</h1>", "</H1>"))


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    with ZipFile(tmp_path / pilot.ARCHIVE, "w") as archive:
        archive.writestr("README.txt", "dummy")
        archive.writestr("ATtRACT_db.txt", TABLE)
        archive.writestr("pwm.txt", MATRIX)
    (tmp_path / pilot.REPORT).write_text(REPORT)
    for name in pilot.DIGESTS:
        digest = hashlib.sha256((tmp_path / name).read_bytes()).hexdigest()
        monkeypatch.setitem(pilot.DIGESTS, name, digest)
    return tmp_path


@pytest.mark.parametrize("name", [pilot.ARCHIVE, pilot.REPORT])
@pytest.mark.parametrize("missing", [True, False])
def test_missing_or_changed_input_stops_before_save(inputs, name, missing):
    if missing:
        (inputs / name).unlink()
    else:
        (inputs / name).write_bytes(b"changed")
    with pytest.raises(FileNotFoundError if missing else ValueError):
        pilot.run(inputs, apply=True)
    assert not (inputs / "assessment.json").exists()


def test_archive_inventory(inputs, monkeypatch):
    path = inputs / pilot.ARCHIVE
    with ZipFile(path, "a") as archive:
        archive.writestr("unexpected", "dummy")
    monkeypatch.setitem(pilot.DIGESTS, path.name, hashlib.sha256(path.read_bytes()).hexdigest())
    with pytest.raises(ValueError, match="members"):
        pilot.run(inputs, apply=True)
    assert not (inputs / "assessment.json").exists()


def test_one_private_study_without_transcript_inference(inputs):
    path = inputs / "assessment.json"
    result = pilot.run(inputs)
    assert not path.exists()
    assert result == {
        "attract_matrix": "M159_0.6",
        "motif_rows": 4,
        "gene": "ENSG00000078328",
        "organism": "Homo sapiens",
        "protein": "RBFOX1",
        "assay": "RNAcompete",
        "primary_pmids": ["23846655"],
        "experiment_checked_by_study_and_protein": "RNCMPT00168",
        "evidence_scope": "in vitro preference",
        "transcript_binding": "unresolved",
        "sha256": pilot.DIGESTS,
    }
    assert pilot.run(inputs, apply=True) == result
    assert path.stat().st_mode & 0o777 == 0o600
    inode = path.stat().st_ino
    assert pilot.run(inputs, apply=True) == result
    assert path.stat().st_ino == inode
    assert json.loads(path.read_bytes()) == result
    path.write_bytes(b"existing review")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(inputs, apply=True)
    assert path.read_bytes() == b"existing review"
