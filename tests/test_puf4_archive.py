"""Check the 3BX2 archive comparison using synthetic mmCIF columns for #383, 2027-01-01 UTC."""

import hashlib
from copy import deepcopy

import pytest

from scripts.adhoc import verify_puf4_archive as checker


def models(date="20120102"):
    """Create minimal projected tables with two distinct polymer rows in each."""
    current = {}
    for category, fields in checker.FIELDS.items():
        for field in fields.split():
            current[f"_{category}.{field}"] = ["1", "2"]
    current["_atom_site.group_PDB"] = ["ATOM", "ATOM"]
    current["_atom_site.auth_asym_id"] = ["A", "B"]
    current["_atom_site.auth_seq_id"] = ["887", "884"]
    current["_atom_site.label_seq_id"] = ["334", "331"]
    current["_pdbx_unobs_or_zero_occ_residues.auth_seq_id"] = ["888", "885"]
    archive = deepcopy(current)
    dates = ["2008-03-11", "2008-07-22"]
    if date == "20120102":
        dates.append("2009-02-24")
    archive.update({
        "_entry.id": ["3BX2"],
        "_citation.id": ["primary"],
        "_citation.pdbx_database_id_PubMed": ["18327269"],
        "_citation.pdbx_database_id_DOI": ["10.1038/nsmb.1390"],
        "_database_PDB_rev.num": [str(i) for i in range(1, len(dates) + 1)],
        "_database_PDB_rev.date": dates,
        "_database_PDB_rev.replaces": ["3BX2"] * len(dates),
    })
    return archive, current


def append_water(archive, **changes):
    water = {
        "group_PDB": "HETATM", "label_entity_id": "5", "label_asym_id": "O", "label_seq_id": ".",
        "label_comp_id": "HOH", "auth_comp_id": "HOH", "auth_asym_id": "A", "auth_seq_id": "1001",
    }
    water.update(changes)
    for field in checker.FIELDS["atom_site"].split():
        archive["_atom_site." + field].append(water.get(field, "other"))


@pytest.mark.parametrize("date", ["20090105", "20120102"])
def test_historical_rows_ignore_order_and_nonpolymer_atoms(date):
    archive, current = models(date)
    for key, column in archive.items():
        if key.startswith("_atom_site."):
            column.reverse()
    append_water(archive)
    checker.compare(archive, current, date)


@pytest.mark.parametrize("changes", [
    {"label_entity_id": "2", "label_asym_id": "D", "label_seq_id": "332", "auth_seq_id": "885",
     "auth_asym_id": "B", "label_comp_id": "HIS", "auth_comp_id": "HIS"},
    {"label_entity_id": "1"}, {"label_asym_id": "D"}, {"label_seq_id": "332"},
    {"label_comp_id": "HIS"}, {"auth_comp_id": "HIS"}, {"group_PDB": "other"},
    {"label_entity_id": "3", "label_comp_id": "SO4", "auth_comp_id": "SO4"},
])
def test_only_known_nonpolymer_rows_may_be_excluded(changes):
    archive, current = models()
    append_water(archive, **changes)
    with pytest.raises(ValueError, match="excluded atom"):
        checker.compare(archive, current, "20120102")


@pytest.mark.parametrize(("actual", "claimed"), [
    ("20090105", "20120102"), ("20120102", "20090105"), ("20090105", "20080107"),
])
def test_snapshot_needs_its_own_revision_history(actual, claimed):
    with pytest.raises(ValueError):
        checker.compare(*models(actual), claimed)


@pytest.mark.parametrize(("column", "wrong"), [
    ("_entry.id", "3BX3"),
    ("_citation.id", "secondary"),
    ("_citation.pdbx_database_id_PubMed", "1"),
    ("_citation.pdbx_database_id_DOI", "other"),
    ("_database_PDB_rev.num", "4"),
    ("_database_PDB_rev.replaces", "3BWT"),
    ("_database_PDB_rev.date", "2011-07-13"),
    ("_atom_site.label_seq_id", "332"),
    ("_atom_site.auth_seq_id", "885"),
    ("_atom_site.Cartn_x", "0.01"),
    ("_atom_site.occupancy", "0"),
    ("_entity_poly_seq.mon_id", "other"),
    ("_pdbx_poly_seq_scheme.pdb_seq_num", "885"),
    ("_pdbx_unobs_or_zero_occ_residues.auth_seq_id", "884"),
])
def test_recheck_changed_source_or_projection(column, wrong):
    archive, current = models()
    archive[column][-1] = wrong
    with pytest.raises(ValueError):
        checker.compare(archive, current, "20120102")


def test_residue_numbers_must_stay_with_their_own_chain():
    archive, current = models()
    archive["_atom_site.auth_asym_id"].reverse()
    with pytest.raises(ValueError):
        checker.compare(archive, current, "20120102")


@pytest.mark.parametrize("category", [
    "atom_site", "entity_poly_seq", "pdbx_poly_seq_scheme", "pdbx_unobs_or_zero_occ_residues",
])
def test_duplicate_rows_do_not_disappear_in_comparison(category):
    archive, current = models()
    for key, column in archive.items():
        if key.startswith(f"_{category}."):
            column.append(column[-1])
    with pytest.raises(ValueError):
        checker.compare(archive, current, "20120102")


def test_missing_residue_record_cannot_disappear():
    archive, current = models()
    for key, column in archive.items():
        if key.startswith("_pdbx_unobs_or_zero_occ_residues."):
            column.pop()
    with pytest.raises(ValueError):
        checker.compare(archive, current, "20120102")


def test_nonpolymer_atoms_alone_cannot_establish_agreement():
    archive, current = models()
    for model in (archive, current):
        for key in model:
            if key.startswith("_atom_site."):
                model[key] = []
        append_water(model)
    with pytest.raises(ValueError):
        checker.compare(archive, current, "20120102")


@pytest.mark.parametrize("change", ["none", "supplement", "assessment"])
def test_private_replay_keeps_original_inputs(tmp_path, monkeypatch, change):
    root = tmp_path.resolve()
    partner, archive = root / "partner377", root / "evidence383"
    partner.mkdir(mode=0o700)
    archive.mkdir(mode=0o700)

    def stage(path, data):
        path.write_bytes(data)
        path.chmod(0o600)
        return hashlib.sha256(data).hexdigest()

    result = {"example": "synthetic"}
    saved = partner / "assessment.json"
    stage(saved, checker.encoded(result))
    digest = stage(partner / checker.puf4.PDB, b"current")
    monkeypatch.setattr(checker.puf4, "DIGESTS", {checker.puf4.PDB: digest})
    files = {
        "3bx2-20090105.cif.gz": b"20090105",
        "3bx2-20120102.cif.gz": b"20120102",
        "41594_2008_BFnsmb1390_MOESM1_ESM.pdf": b"synthetic supplement",
    }
    assert files.keys() == checker.DIGESTS.keys()
    monkeypatch.setattr(checker, "DIGESTS", {k: stage(archive / k, v) for k, v in files.items()})

    def replay(folder, *, apply):
        assert folder == partner and apply is False
        return result

    dates = []

    def read_cif(data):
        if data == b"current":
            return models()[1]
        dates.append(data.decode())
        return models(data.decode())[0]

    monkeypatch.setattr(checker.puf4, "run", replay)
    monkeypatch.setattr(checker, "read_cif", read_cif)
    if change == "supplement":
        (archive / "41594_2008_BFnsmb1390_MOESM1_ESM.pdf").write_bytes(b"changed")
    elif change == "assessment":
        saved.write_bytes(b"{}")

    def state():
        return {p: (p.stat().st_ino, p.stat().st_mtime_ns, p.read_bytes())
                for p in root.rglob("*") if p.is_file()}

    before = state()
    if change == "none":
        checker.run(root)
        assert sorted(dates) == ["20090105", "20120102"]
    else:
        with pytest.raises(ValueError, match="SHA-256" if change == "supplement" else "assessment"):
            checker.run(root)
    assert state() == before
