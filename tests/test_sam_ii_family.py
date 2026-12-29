"""Synthetic identifiers and table counts for #101, 2026-12-29 UTC."""

import gzip
import hashlib
import json

import pytest

from scripts.adhoc import verify_sam_ii_family as pilot

HEADER = "\t".join(pilot.HEADER.split()) + "\n"
CONTROL = "RF00162\t1xyz\tA\t1\t3\t10\t0.1\t1\t3\trfam\n"
OTHER = CONTROL.replace("RF00162", "RF99999")
REGION = CONTROL.replace("rfam", "000000\t1")
REST = REGION.replace("RF00162", "RF99999").replace("000000\t1", "000000\t0")


def hub():
    return HEADER + CONTROL * 31 + OTHER * 14495 + OTHER.replace("rfam", "rna3dhub") * 2313


def tables():
    return {
        pilot.catalogue.SYMBOLS: b"RF00162\tSAM\nRF00521\tSAM_alpha\n",
        pilot.OLDER: gzip.compress((REGION * 29 + REST * 18927).encode()),
        pilot.catalogue.REGIONS: gzip.compress((REGION * 29 + REST * 21190).encode()),
    }


def chains():
    data = {}
    for letter, offset in zip("ABC", (0, 200, 400), strict=True):
        for i in range(1, 53):
            scheme = {
                "asym_id": letter, "entity_id": "1", "seq_id": str(i), "pdb_strand_id": letter,
                "pdb_seq_num": str(i), "auth_seq_num": str(i + offset), "pdb_ins_code": ".",
            }
            for name, value in scheme.items():
                data.setdefault(f"_pdbx_poly_seq_scheme.{name}", []).append(value)
            atom = {
                "pdbx_PDB_model_num": "1", "label_asym_id": letter, "label_entity_id": "1",
                "label_seq_id": str(i), "auth_asym_id": letter, "auth_seq_id": str(i),
                "pdbx_PDB_ins_code": "?",
            }
            for name, value in atom.items():
                data.setdefault(f"_atom_site.{name}", []).append(value)
    return data


def cluster():
    group = {f"2qwy_{c}": {
        "length": 52, "release_date": "2008-01-22", "resolution": 2.8,
        "sequence": "private", "structure_method": "x-ray diffraction",
    } for c in "ABC"}
    return {"component_1": {"2qwy_B": group}}


@pytest.mark.parametrize("field,value", [
    ("_atom_site.auth_seq_id", "201"), ("_atom_site.auth_asym_id", "A"),
    ("_atom_site.label_entity_id", "5"), ("_atom_site.label_asym_id", "K"),
    ("_atom_site.pdbx_PDB_model_num", "2"), ("_atom_site.pdbx_PDB_ins_code", "B"),
    ("_atom_site.label_seq_id", "2"), ("_pdbx_poly_seq_scheme.auth_seq_num", "1"),
    ("_pdbx_poly_seq_scheme.pdb_seq_num", "201"), ("_pdbx_poly_seq_scheme.pdb_ins_code", "A"),
])
def test_numbering_change_in_second_copy(field, value):
    cif = chains()
    cif[field][52] = value
    with pytest.raises(ValueError):
        pilot.check_numbering(cif)


def test_sam_also_uses_author_chain_a():
    cif = chains()
    for name, value in cif.items():
        if name.startswith("_atom_site."):
            value.append(value[0])
    cif["_atom_site.label_asym_id"][-1] = "H"
    cif["_atom_site.label_entity_id"][-1] = "5"
    cif["_atom_site.auth_seq_id"][-1] = "100"
    result = pilot.check_numbering(cif)
    assert set(result) == set("ABC")
    assert result["C"]["pdbx_poly_seq_scheme.auth_seq_num"] == [401, 452]
    assert result["C"]["atom_site.auth_seq_id"] == [1, 52]


@pytest.mark.parametrize("change", ["missing", "duplicate", "renamed", "family", "date", "length"])
def test_do_not_inherit_a_representative_assignment(change):
    data = cluster()
    group = data["component_1"]["2qwy_B"]
    if change == "missing":
        del group["2qwy_B"]
    elif change == "duplicate":
        data["component_2"] = {"1xyz_A": {"2qwy_B": {}}}
    elif change == "renamed":
        data["other"] = data.pop("component_1")
    elif change == "family":
        group["2qwy_A"]["rfam"] = "RF00521"
    elif change == "date":
        group["2qwy_A"]["release_date"] = "2008-02-01"
    else:
        group["2qwy_C"]["length"] = 51
    with pytest.raises(ValueError):
        pilot.check_cluster(data)


@pytest.mark.parametrize("row", [
    OTHER.replace("1xyz", "2qWy"), OTHER.replace("RF99999", "RF00521"),
    OTHER.replace("rfam", "rna3dhub").replace("1xyz", "2QWY"),
    OTHER.replace("rfam", "rna3dhub").replace("RF99999", "RF00521"),
    OTHER.replace("rfam", "other"), OTHER.replace("RF99999", "rf00521"), OTHER.rstrip() + "\textra\n",
])
def test_hub_rechecks_either_target_and_both_providers(row):
    with pytest.raises(ValueError, match="assignment|new family"):
        pilot.check_hub(HEADER + row)


@pytest.mark.parametrize("old,new", [("mapped_by", "method"), ("rfam\n", "rna3dhub\n"), (CONTROL, "")])
def test_header_counts_and_control_credit(old, new):
    with pytest.raises(ValueError, match="header|coverage"):
        pilot.check_hub(hub().replace(old, new, 1))


@pytest.mark.parametrize("filename", [pilot.OLDER, pilot.catalogue.REGIONS])
@pytest.mark.parametrize("needle,change", [("RF99999", "RF00521"), ("1xyz", "2qWy")])
@pytest.mark.parametrize("row", [REST, REGION])
def test_both_releases_and_significance_flags(filename, needle, change, row):
    data = tables()
    target = row.replace("RF00162", "RF99999").replace(needle, change)
    data[filename] = gzip.compress((REGION + target).encode())
    with pytest.raises(ValueError, match="Reassess"):
        pilot.check_tables(data)


def test_no_truncated_or_swapped_releases():
    data = tables()
    data[pilot.OLDER] = data[pilot.catalogue.REGIONS]
    with pytest.raises(ValueError, match="15.0"):
        pilot.check_tables(data)


def test_one_private_assessment(tmp_path, monkeypatch):
    inputs = {
        **tables(), pilot.HUB: hub().encode(), pilot.db.BUNDLE: b"bundle", pilot.catalogue.MODEL: b"model",
    }
    for name, data in inputs.items():
        (tmp_path / name).write_bytes(data)
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(pilot.db, "read_clusters", lambda _: cluster())
    monkeypatch.setattr(pilot.catalogue, "read_cif", lambda _: chains())
    result = {"pmid": "18204466", "structure": "2QWY/1.2"}
    monkeypatch.setattr(pilot.catalogue, "sam_structure", lambda _: result)
    output = tmp_path / "assessment.json"
    preview = pilot.run(tmp_path)
    assert not output.exists()
    assert preview["RF00521_assignment"] == "unresolved"
    assert preview["family_interval"] is None and preview["new_studies"] == 0
    assert preview["rna_3d_hub"]["RF00162_by_provider"] == {"rfam": 31}
    assert len(preview["rna3db"]["members"]) == 3
    assert pilot.run(tmp_path, apply=True) == preview
    inode = output.stat().st_ino
    assert json.loads(output.read_bytes()) == preview
    assert "private" not in output.read_text()
    pilot.run(tmp_path, apply=True)
    assert output.stat().st_ino == inode
    for name, data in inputs.items():
        (tmp_path / name).write_bytes(b"changed")
        with pytest.raises(ValueError, match="SHA-256"):
            pilot.run(tmp_path, apply=True)
        (tmp_path / name).write_bytes(data)
    assert json.loads(output.read_bytes()) == preview
    output.write_bytes(b"prior assessment")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(tmp_path, apply=True)
    assert output.read_bytes() == b"prior assessment"
