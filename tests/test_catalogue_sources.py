"""Synthetic catalogue checks for #100, 2026-12-28. No real source files."""

import gzip
import hashlib
import json

import pytest
from Bio.PDB.vectors import Vector

from scripts.adhoc import verify_catalogue_sources as pilot

SYMBOLS = "RF00162\tSAM\nRF00521\tSAM_alpha\n"
REGION = "RF00162\t1xyz\tA\t1\t3\t10.0\t0.1\t1\t3\t000000\t1\n"


def test_family_lookup_does_not_assert_structure_assignment():
    report = pilot.rfam_check(SYMBOLS, REGION)
    assert report["RF00162_rows"] == 1
    assert report["assignment"] == "unresolved"
    assert report["RF00521_rows"] == report["2QWY_rows"] == 0
    with pytest.raises(ValueError, match="symbols"):
        pilot.rfam_check(SYMBOLS.replace("SAM_alpha", "SAM"), REGION)


@pytest.mark.parametrize("line", [
    REGION.replace("1xyz", "2qWy"),
    REGION.replace("1xyz", "2qwy").replace("000000\t1", "000000\t0"),
    REGION.replace("RF00162", "RF00521"),
    REGION.replace("000000\t1", "000000\t2"),
    REGION.replace("RF00162", "RF00521").replace("000000\t1", "000000\t0"),
    REGION.replace("\tA", ""),
    REGION.replace("1xyz", "???"),
    REGION.replace("RF00162", "rf00521"),
])
def test_recheck_even_insignificant_or_unexpected_mapping(line):
    with pytest.raises(ValueError):
        pilot.rfam_check(SYMBOLS, REGION + line)


def test_require_positive_control():
    insignificant = REGION.replace("000000\t1", "000000\t0")
    with pytest.raises(ValueError, match="control"):
        pilot.rfam_check(SYMBOLS, REGION.replace("RF00162", "RF99999"))
    with pytest.raises(ValueError, match="significant"):
        pilot.rfam_check(SYMBOLS, insignificant)
    assert pilot.rfam_check(SYMBOLS, REGION + insignificant)["RF00162_rows"] == 2


def test_orientation_and_degenerate_geometry():
    g = dict.fromkeys(pilot.RINGS["G"].split(), Vector(0, 0, 0))
    c = dict.fromkeys(pilot.RINGS["C"].split(), Vector(3, 0, 0))
    g["C1'"] = Vector(0, 1, 0)
    c["C1'"] = Vector(3, 1, 0)
    assert pilot.cis_score(g, c) == pytest.approx(1)
    c["C1'"] = Vector(3, -1, 0)
    assert pilot.cis_score(g, c) == pytest.approx(-1)
    c["C1'"] = Vector(2, 0, 0)
    with pytest.raises(ValueError, match="Undefined"):
        pilot.cis_score(g, c)


def test_flank_distances_and_rejected_controls(monkeypatch):
    # Distinct synthetic contact lengths expose swapped atom lookups.
    monkeypatch.setattr(pilot.atlas, "map_loop", lambda *_: ([{"base": "G"}, {"base": "C"}], 159))
    contact_x = {
        ("G", "O6"): 0.1, ("C", "N4"): 2.937,
        ("G", "N1"): 0.2, ("C", "N3"): 2.948,
        ("G", "N2"): 0.3, ("C", "O2"): 2.837,
    }
    sites = []
    for base, label, x, extras in [("G", "48", 0, ["O6", "N2"]), ("C", "53", 3, ["N4", "O2"])]:
        for atom in [*pilot.RINGS[base].split(), *extras, "C1'"]:
            y = int(atom == "C1'")
            coord = contact_x.get((base, atom), x)
            sites.append(["1", "A", label, base, atom, "1", str(coord), str(y), "0"])
    monkeypatch.setattr(pilot.atlas, "rows", lambda *_: sites)
    units = ["first", "last"]
    result = pilot.flank_geometry({}, units)
    assert result["heavy_atom_distances_angstrom"] == {"O6-N4": 2.837, "N1-N3": 2.748, "N2-O2": 2.537}
    for atom in ("N4", "N3", "O2"):
        site = next(row for row in sites if row[3:5] == ["C", atom])
        old = site[6]
        site[6] = "30"
        with pytest.raises(ValueError, match="contacts"):
            pilot.flank_geometry({}, units)
        site[6] = old
    sites[-1][5] = "0"
    with pytest.raises(ValueError, match="occupancy"):
        pilot.flank_geometry({}, units)
    sites[-1][5] = "1"
    sites[-1][7] = "-1"
    with pytest.raises(ValueError, match="cis"):
        pilot.flank_geometry({}, units)
    sites[-1][7] = "nan"
    with pytest.raises(ValueError, match="Nonfinite"):
        pilot.flank_geometry({}, units)
    sites[-1][7] = "1"
    sites.append(sites[0])
    with pytest.raises(ValueError, match="Ambiguous"):
        pilot.flank_geometry({}, units)
    sites.pop()
    sites.pop()
    with pytest.raises(ValueError, match="Missing"):
        pilot.flank_geometry({}, units)


def model():
    """One artificial point per RNA residue and one ligand atom for a distance control."""
    cif = {
        "_entry.id": ["2QWY"],
        "_pdbx_audit_revision_history.data_content_type": ["Structure model"],
        "_pdbx_audit_revision_history.major_revision": ["1"],
        "_pdbx_audit_revision_history.minor_revision": ["2"],
        "_pdbx_audit_revision_history.revision_date": ["2024-02-21"],
        "_citation.id": ["primary"],
        "_citation.pdbx_database_id_PubMed": ["18204466"],
        "_citation.pdbx_database_id_DOI": ["10.1038/nsmb.1371"],
        "_entity_poly.entity_id": ["1"],
        "_entity_poly.type": ["polyribonucleotide"],
    }
    fields = (
        "pdbx_PDB_model_num auth_asym_id label_asym_id label_entity_id label_comp_id "
        "label_seq_id auth_seq_id label_atom_id label_alt_id occupancy type_symbol Cartn_x Cartn_y Cartn_z"
    )
    sites = [f"1 A A 1 G {i} {i} N1 . 1 N {i} 0 0" for i in range(1, 53)]
    sites.extend([
        "1 B B 1 A 1 1 N1 . 1 N 0 0 0", "1 C C 1 A 1 1 N1 . 1 N 0 0 0",
        "1 B K 5 SAM . 300 O1 . 1 O 0 0 0", "1 C O 5 SAM . 500 O1 . 1 O 0 0 0",
        "1 A H 5 SAM . 100 O1 . 1 O 1 2.58 0",
    ])
    columns = zip(*(line.split() for line in sites), strict=True)
    for field, values in zip(fields.split(), columns, strict=True):
        cif["_atom_site." + field] = list(values)
    return cif


@pytest.mark.parametrize("key, bad", [
    ("_entry.id", "2QWX"),
    ("_pdbx_audit_revision_history.minor_revision", "1"),
    ("_citation.pdbx_database_id_PubMed", "6197186"),
    ("_citation.id", "secondary"),
    ("_entity_poly.type", "polypeptide(L)"),
    ("_atom_site.label_comp_id", "SAH"),
    ("_atom_site.label_asym_id", "K"),
    ("_atom_site.auth_asym_id", "B"),
    ("_atom_site.occupancy", "0"),
    ("_atom_site.label_alt_id", "B"),
    ("_atom_site.Cartn_y", "nan"),
    ("_atom_site.Cartn_y", "15"),
])
def test_structure_identity_and_contact(key, bad):
    cif = model()
    assert pilot.sam_structure(cif)["minimum_heavy_atom_distance_angstrom"] == 2.58
    cif[key][-1] = bad
    with pytest.raises(ValueError):
        pilot.sam_structure(cif)


@pytest.mark.parametrize("column, bad", [
    ("label_seq_id", "53"), ("label_seq_id", "2"), ("label_entity_id", "2"),
    ("label_comp_id", "X"), ("auth_asym_id", "B"), ("label_alt_id", "A"),
])
def test_reject_changed_rna_site(column, bad):
    cif = model()
    cif["_atom_site." + column][0] = bad
    with pytest.raises(ValueError):
        pilot.sam_structure(cif)


def test_unexpected_rna_or_ligand_chains():
    for row in (52, 54):
        cif = model()
        cif["_atom_site.label_asym_id"][row] = "Z"
        with pytest.raises(ValueError, match="inventory"):
            pilot.sam_structure(cif)


@pytest.mark.parametrize("element", ["H", "D"])
def test_hydrogen_does_not_change_contact(element):
    cif = model()
    for key, values in cif.items():
        if key.startswith("_atom_site."):
            values.append(values[0])
    cif["_atom_site.type_symbol"][-1] = element
    cif["_atom_site.label_atom_id"][-1] = element
    cif["_atom_site.Cartn_y"][-1] = "2.57"
    assert pilot.sam_structure(cif)["minimum_heavy_atom_distance_angstrom"] == 2.58


def test_new_protein_or_substrate_claim_stops_the_check(tmp_path, monkeypatch):
    abstract = tmp_path / pilot.go.ABSTRACT.name
    abstract.write_bytes(b"fixture")
    with pytest.raises(ValueError, match="abstract"):
        pilot.rnase_p(abstract)
    monkeypatch.setitem(pilot.go.DIGESTS, abstract.name, hashlib.sha256(b"fixture").hexdigest())
    assert pilot.rnase_p(abstract)["new_studies"] == 0
    monkeypatch.setattr(pilot.go, "assess", lambda _: "cleavage only")
    with pytest.raises(ValueError, match="RNA-alone"):
        pilot.rnase_p(abstract)


def test_private_repeat_and_changed_input(tmp_path, monkeypatch):
    files = {pilot.SYMBOLS: SYMBOLS.encode(), pilot.REGIONS: gzip.compress(REGION.encode()),
             pilot.MODEL: b"fictional"}
    for name, data in files.items():
        (tmp_path / name).write_bytes(data)
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(pilot.atlas, "verified_bytes", lambda *_: b"fixture")
    monkeypatch.setattr(pilot.atlas, "atlas_units", lambda _: [])
    monkeypatch.setattr(pilot, "read_cif", lambda _: model())
    monkeypatch.setattr(pilot, "flank_geometry", lambda *_: {})
    monkeypatch.setattr(pilot, "rnase_p", lambda _: {})
    args = (tmp_path, tmp_path, tmp_path / "fixture")
    dest = tmp_path / "assessment.json"
    result = pilot.run(*args)
    assert not dest.exists()
    assert pilot.run(*args, apply=True) == result
    original = dest.read_bytes()
    assert json.loads(original)["rfam"]["assignment"] == "unresolved"
    assert dest.stat().st_mode & 0o077 == 0
    pilot.run(*args, apply=True)
    assert dest.read_bytes() == original
    for name, data in files.items():
        (tmp_path / name).write_bytes(data + b"changed")
        with pytest.raises(ValueError, match="Changed input"):
            pilot.run(*args, apply=True)
        (tmp_path / name).write_bytes(data)
        assert dest.read_bytes() == original
    dest.write_bytes(b"existing")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(*args, apply=True)
    assert dest.read_bytes() == b"existing"
