"""Test one RNA3DB provenance check with synthetic metadata for #135, 2026-12-29 UTC."""

import gzip
import hashlib
import io
import json
import tarfile

import pytest
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from scripts.adhoc import verify_rna3db as pilot


def cluster():
    return {
        "component_4": {
            "2r8s_R": {
                "1hr2_A": {"release_date": "2001-04-12"},
                "1hr2_B": {"release_date": "2001-04-12"},
                "2r8s_R": {"release_date": "2007-12-04"},
            }
        },
        "component_0": {"other": {"other": {}}},
    }


def bundle(data, *, copies=1, link=False):
    stream = io.BytesIO()
    with tarfile.open(fileobj=stream, mode="w:gz") as tar:
        for _ in range(copies):
            member = tarfile.TarInfo(pilot.MEMBER)
            if link:
                member.type = tarfile.SYMTYPE
                member.linkname = "other"
            else:
                member.size = len(data)
            tar.addfile(member, io.BytesIO(data))
    return stream.getvalue()


def cif(pdb):
    """Only the identifiers used by the checker. No coordinates or residue data."""
    if pdb == "1HR2":
        first, last, chains = "2001-04-12", "2023-08-09", "A,B"
        labels = "1 A A\n1 B B"
        citation = "11286889 '10.1016/S0969-2126(01)00579-2'"
    else:
        first, last, chains = "2007-12-04", "2024-10-30", "R"
        labels = "1 R A\n1 R A\n2 R Z"
        citation = "18162543 10.1073/pnas.0709082105"
    return f"""data_{pdb}
_entry.id {pdb}
loop_
_pdbx_audit_revision_history.data_content_type
_pdbx_audit_revision_history.major_revision
_pdbx_audit_revision_history.minor_revision
_pdbx_audit_revision_history.revision_date
'Structure model' 1 0 {first}
'Structure model' 1 3 {last}
#
_entity_poly.entity_id 1
_entity_poly.type polyribonucleotide
_entity_poly.pdbx_strand_id {chains}
loop_
_atom_site.label_entity_id
_atom_site.auth_asym_id
_atom_site.label_asym_id
{labels}
#
loop_
_citation.id
_citation.pdbx_database_id_PubMed
_citation.pdbx_database_id_DOI
other 999 example
primary {citation}
#
"""


@pytest.mark.parametrize("copies", [0, 2])
def test_member_must_be_unique(copies):
    with pytest.raises(ValueError, match="one regular"):
        pilot.read_clusters(bundle(b"{}", copies=copies))


def test_linked_member_rejected():
    with pytest.raises(ValueError, match="one regular"):
        pilot.read_clusters(bundle(b"", link=True))


@pytest.mark.parametrize("data", [
    b'{"component_4":{},"component_4":{}}',
    b'{"component_4":{"2r8s_R":{},"2r8s_R":{}}}',
    b'{"component_4":{"2r8s_R":{"1hr2_A":{},"1hr2_A":{}}}}',
])
def test_duplicate_json_keys(data):
    with pytest.raises(ValueError, match="Repeated"):
        pilot.read_clusters(bundle(data))


@pytest.mark.parametrize(("old", "new"), [
    ("component_4", "component_0x"), ("2r8s_R", "2r8s_A"), ("1hr2_A", "1hr2_a"),
    ("1hr2_B", "other"), ("2001-04-12", "2001-04-13"), ("2007-12-04", "2026-01-05"),
])
def test_wrong_cluster_or_metadata(old, new):
    changed = json.loads(json.dumps(cluster()).replace(old, new))
    with pytest.raises(ValueError):
        pilot.check_members(changed)


@pytest.mark.parametrize("data", [
    None, [], {"component_4": None}, {"component_4": {"2r8s_R": []}},
    {**cluster(), "component_0": 1}, {**cluster(), "component_0": {"other": None}},
])
def test_malformed_cluster_nodes(data):
    with pytest.raises(ValueError, match="JSON object"):
        pilot.check_members(data)


@pytest.mark.parametrize("member", [None, [], "invalid", {}, {"release_date": None}])
def test_malformed_selected_metadata(member):
    data = cluster()
    data["component_4"]["2r8s_R"]["1hr2_A"] = member
    with pytest.raises(ValueError):
        pilot.check_members(data)


@pytest.mark.parametrize("chain", ["1hr2_A", "1hr2_B", "2r8s_R", "extra"])
def test_exact_membership(chain):
    data = cluster()
    members = data["component_4"]["2r8s_R"]
    if chain == "extra":
        members[chain] = {}
    else:
        del members[chain]
    with pytest.raises(ValueError):
        pilot.check_members(data)


@pytest.mark.parametrize("component", ["component_0", "component_4"])
@pytest.mark.parametrize("collision", [{"1hr2_A": {}}, {"another": {"2r8s_R": {}}}])
def test_other_cluster_cannot_claim_selected_chain(component, collision):
    data = cluster()
    data[component].update(collision)
    with pytest.raises(ValueError, match="different cluster"):
        pilot.check_members(data)


@pytest.mark.parametrize(("old", "new"), [
    ("_entry.id 2R8S", "_entry.id 1HR2"), ("1 0 2007", "1 0 2008"), ("1 3 2024", "1 4 2024"),
    ("2024-10-30", "2026-02-01"), ("polyribonucleotide", "other"), ("entity_id 1", "entity_id 2"),
    ("strand_id R", "strand_id A"), ("strand_id R", "strand_id R,R"),
    ("1 R A", "1 A R"), ("1 R A", "1 R B"), ("2 R Z", "1 R B"), ("1 R A", "2 R A"),
    ("primary ", "secondary "), ("18162543", "11286889"), ("0709082105", "wrong"),
    ("other 999 example", "primary 999 example"),
])
def test_recheck_pdb_metadata(old, new):
    text = cif("2R8S")
    assert old in text
    with pytest.raises(ValueError):
        pilot.check_entry("2R8S", MMCIF2Dict(io.StringIO(text.replace(old, new))))


@pytest.mark.parametrize(("pdb", "before", "same_day"), [
    ("1HR2", "2023-08-08", "2023-08-09"),
    ("2R8S", "2024-10-29", "2024-10-30"),
])
def test_snapshot_cutoff(pdb, before, same_day, monkeypatch):
    data = MMCIF2Dict(io.StringIO(cif(pdb)))
    monkeypatch.setattr(pilot, "SNAPSHOT", before)
    with pytest.raises(ValueError, match="postdates"):
        pilot.check_entry(pdb, data)
    monkeypatch.setattr(pilot, "SNAPSHOT", same_day)
    assert pilot.check_entry(pdb, data)[0] == pilot.REFERENCES[pdb].pmid


@pytest.fixture
def files(tmp_path, monkeypatch):
    inputs = {
        pilot.BUNDLE: bundle(json.dumps(cluster()).encode()),
        "1hr2-v1-3.cif.gz": gzip.compress(cif("1HR2").encode()),
        "2r8s-v1-3.cif.gz": gzip.compress(cif("2R8S").encode()),
    }
    for filename, data in inputs.items():
        (tmp_path / filename).write_bytes(data)
        monkeypatch.setitem(pilot.DIGESTS, filename, hashlib.sha256(data).hexdigest())
    return tmp_path


@pytest.mark.parametrize("name", list(pilot.DIGESTS))
def test_changed_or_missing_input(files, name):
    path = files / name
    path.write_bytes(b"other release")
    with pytest.raises(ValueError, match="SHA-256"):
        pilot.run(files, apply=True)
    path.unlink()
    with pytest.raises(FileNotFoundError):
        pilot.run(files, apply=True)
    assert not (files / "assessment.json").exists()


def test_one_cluster_counts_each_member_once(files):
    out = files / "assessment.json"
    result = pilot.run(files)
    assert not out.exists()
    assert result == {
        "release": "2026-01-05-full-release",
        "pdb_snapshot": "2026-01-05",
        "rfam_release_per_release_notes": "15.0",
        "component": "component_4",
        "representative": "2r8s_R",
        "member_chains": 3,
        "distinct_pdb_entries": 2,
        "distinct_primary_citations": 2,
        "experimental_independence": "not assessed",
        "sha256": pilot.DIGESTS,
    }
    assert pilot.run(files, apply=True) == json.loads(out.read_bytes()) == result
    inode = out.stat().st_ino
    assert out.stat().st_mode & 0o777 == 0o600
    assert pilot.run(files, apply=True) == result
    assert out.stat().st_ino == inode
    out.write_bytes(b"preserve")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(files, apply=True)
    assert out.read_bytes() == b"preserve"
