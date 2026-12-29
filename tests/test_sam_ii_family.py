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
                "pdbx_PDB_ins_code": "?", "label_comp_id": "X", "auth_comp_id": "X",
            }
            for name, value in atom.items():
                data.setdefault(f"_atom_site.{name}", []).append(value)
    for label, author, number in [("H", "A", "100"), ("K", "B", "300"), ("O", "C", "500")]:
        ligand = {
            "pdbx_PDB_model_num": "1", "label_asym_id": label, "label_entity_id": "5",
            "label_seq_id": ".", "auth_asym_id": author, "auth_seq_id": number,
            "pdbx_PDB_ins_code": "?", "label_comp_id": "SAM", "auth_comp_id": "SAM",
        }
        for name, value in ligand.items():
            data[f"_atom_site.{name}"].append(value)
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


@pytest.mark.parametrize("field,value", [
    ("auth_seq_id", "100"), ("auth_seq_id", "18"), ("label_entity_id", "4"),
    ("label_comp_id", "X"), ("auth_comp_id", "X"), ("auth_asym_id", "A"),
    ("label_asym_id", "H"), ("label_seq_id", "1"), ("pdbx_PDB_ins_code", "B"),
])
@pytest.mark.parametrize("index", [-2, -1])
def test_second_and_third_sam(field, value, index):
    cif = chains()
    cif[f"_atom_site.{field}"][index] = value
    with pytest.raises(ValueError, match="SAM|shares an RNA"):
        pilot.check_numbering(cif)


def test_extra_atom_with_full_coverage():
    cif = chains()
    for name, values in cif.items():
        if name.startswith("_atom_site."):
            values.append(values[0])
    assert pilot.check_numbering(cif)["A"]["auth_asym_id"] == "A"
    cif["_atom_site.pdbx_PDB_model_num"][-1] = "2"
    with pytest.raises(ValueError, match="model 1"):
        pilot.check_numbering(cif)


def test_sam_also_uses_author_chain_a():
    cif = chains()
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
    CONTROL.replace("1xyz", "2qWy"), OTHER.replace("1xyz", "2qWy"), OTHER.replace("RF99999", "RF00521"),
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


def test_control_provider_swap_preserves_both_totals():
    original = hub()
    other_provider = OTHER.replace("rfam", "rna3dhub")
    swapped = original.replace(CONTROL, CONTROL.replace("rfam", "rna3dhub"), 1)
    swapped = swapped.replace(other_provider, OTHER, 1)
    for suffix in ("\trfam\n", "\trna3dhub\n"):
        assert swapped.count(suffix) == original.count(suffix)
    with pytest.raises(ValueError, match="control attribution"):
        pilot.check_hub(swapped)


@pytest.mark.parametrize("name", [pilot.OLDER, pilot.catalogue.REGIONS])
def test_target_entry_in_control(name):
    data = tables()
    data[name] = gzip.compress(REGION.replace("1xyz", "2Qwy").encode())
    with pytest.raises(ValueError, match="Reassess"):
        pilot.check_tables(data)


def test_no_truncated_or_swapped_releases():
    data = tables()
    data[pilot.OLDER] = data[pilot.catalogue.REGIONS]
    with pytest.raises(ValueError, match="15.0"):
        pilot.check_tables(data)


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    directory = tmp_path.resolve() / "family"
    directory.mkdir(mode=0o700)
    inputs = {
        **tables(), pilot.HUB: hub().encode(), pilot.db.BUNDLE: b"bundle", pilot.catalogue.MODEL: b"model",
    }
    assert inputs.keys() == pilot.DIGESTS.keys()
    for name, data in inputs.items():
        (directory / name).write_bytes(data)
        (directory / name).chmod(0o600)
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(pilot.db, "read_clusters", lambda _: cluster())
    monkeypatch.setattr(pilot.catalogue, "read_cif", lambda _: chains())
    result = {"pmid": "18204466", "structure": "2QWY/1.2"}
    monkeypatch.setattr(pilot.catalogue, "sam_structure", lambda _: result)
    return directory, inputs


def test_one_private_assessment(workspace):
    tmp_path, inputs = workspace
    previous = tmp_path / "assessment.json"
    previous.write_bytes(b"original")
    output = tmp_path / "assessment-v2.json"
    preview = pilot.run(tmp_path)
    assert not output.exists()
    assert preview["RF00521_assignment"] == "unresolved"
    assert preview["family_interval"] is None and preview["new_studies"] == 0
    assert preview["rna_3d_hub"]["RF00162_by_provider"] == {"rfam": 31}
    assert preview["rna_3d_hub"]["last_modified_utc"] == "2026-12-23T11:55:52Z"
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
    assert previous.read_bytes() == b"original"


@pytest.mark.parametrize("target", [
    "directory", "parent", "ancestor", "writable", "file", "link", "traversal",
])
def test_redirected_or_public_inputs(workspace, target):
    folder, _ = workspace
    directory = folder
    source = folder / pilot.HUB
    if target == "directory":
        folder.chmod(0o755)
    elif target == "parent":
        directory = folder.parent / "alias"
        directory.symlink_to(folder, target_is_directory=True)
    elif target == "ancestor":
        alias = folder / "alias"
        alias.symlink_to(folder.parent, target_is_directory=True)
        directory = alias / folder.name
    elif target == "writable":
        parent = folder.parent / "shared"
        parent.mkdir()
        folder = directory = folder.rename(parent / folder.name)
        parent.chmod(0o770)
    elif target == "file":
        source.chmod(0o644)
    elif target == "link":
        other = source.rename(folder / "other")
        source.symlink_to(other)
    else:
        directory = folder / ".." / folder.name
    with pytest.raises(ValueError, match="private|workspace"):
        pilot.run(directory, apply=True)
    assert not (folder / pilot.OUTPUT).exists()


@pytest.mark.parametrize("case", ["broad", "symlink", "hardlink", "dangling"])
def test_unsafe_existing_assessment(workspace, case):
    folder, _ = workspace
    pilot.run(folder, apply=True)
    output = folder / pilot.OUTPUT
    expected = output.read_bytes()
    preserved = output
    if case == "broad":
        output.chmod(0o644)
    elif case == "hardlink":
        (folder / "other").hardlink_to(output)
    else:
        preserved = output.rename(folder / "other")
        output.symlink_to(preserved if case == "symlink" else folder / "absent")
    before = output.lstat()
    with pytest.raises(ValueError) as error:
        pilot.run(folder, apply=True)
    assert str(error.value) == f"Expected a private regular file you own with one link at {output}"
    assert output.lstat() == before
    assert not (folder / "absent").exists()
    assert preserved.read_bytes() == expected


@pytest.mark.parametrize("prefix", ["--a", "--ap", "--app", "--appl"])
def test_reject_option_prefixes(monkeypatch, prefix):
    def fail(*args, **kwargs):
        pytest.fail("A partial option ran the check")

    monkeypatch.setattr(pilot, "run", fail)
    with pytest.raises(SystemExit) as failure:
        pilot.main([prefix])
    assert failure.value.code == 2


def test_write_only_with_complete_flag(workspace, monkeypatch):
    folder, _ = workspace
    monkeypatch.setattr(pilot, "PILOT", folder)
    pilot.main([])
    assert not (folder / pilot.OUTPUT).exists()
    pilot.main(["--apply"])
    assert (folder / pilot.OUTPUT).stat().st_size > 0
