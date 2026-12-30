"""Offline #51 controls (2026-12-27 UTC) using artificial strings and temporary archive files."""

import gzip
import hashlib
import json
import os

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from scripts.adhoc import verify_family_interval as pilot
from scripts.adhoc import verify_family_occurrence as occ

# Distinct markers at the boundaries make a one-position error observable.
NATIVE = "CCCC" + "T" + "A" * 287 + "G" * 11
MEMBER = ">X01037.1/5-292\n" + NATIVE[4:292] + "\n"
CENTRAL = ">URS00000478B7_9606 test description\n" + NATIVE[4:].replace("T", "U") + "\n"
LINK = "URS00000478B7\tSRPDB\tHomo.sapi._X01037\t9606\tcircRNA\tSRP RNA\r\n"


def inputs(*, version="1", taxon="9606", member=MEMBER, central=CENTRAL, mapping=LINK,
           clan="CL00003\tMetazoa_SRP\n", native=NATIVE):
    source = SeqRecord(Seq(native), id=f"X01037.{version}", description="fixture")
    source.annotations["molecule_type"] = "DNA"
    source.features = [
        SeqFeature(SimpleLocation(0, len(native)), type="source",
                   qualifiers={"db_xref": [f"taxon:{taxon}"]})
    ]
    return {
        pilot.FAMILY: gzip.compress(member.encode()),
        pilot.CLANS: clan.encode(),
        pilot.SOURCE: source.format("embl").encode(),
        pilot.MAPPING: mapping.encode(),
        pilot.SEQUENCES: gzip.compress(central.encode()),
    }


def stage(tmp_path, monkeypatch, **changes):
    for name, data in inputs(**changes).items():
        (tmp_path / name).write_bytes(data)
        # Exercise record checks independently of the public archive pins.
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(data).hexdigest())


def test_distinct_extents_and_repeat(tmp_path, monkeypatch):
    stage(tmp_path, monkeypatch)
    path = tmp_path / "comparison.json"
    dry = pilot.run(tmp_path)
    assert not path.exists()
    item = json.loads(dry)
    assert item["rfam"]["member"] == "X01037.1/5-292"
    assert item["rfam"]["length"] == 288
    assert item["rfam"]["strand"] == "+"
    assert item["ena"]["length"] == 303
    assert item["rnacentral"]["length"] == 299
    assert item["placement"]["rnacentral_on_ena"] == [5, 303]
    assert item["placement"]["rfam_on_rnacentral"] == [1, 288]
    assert item["placement"]["same_extent"] is False
    assert item["placement"]["uncovered_3prime"] == 11
    assert item["rnacentral"]["urs"] == "URS00000478B7"
    assert item["rnacentral"]["species_id"] == "URS00000478B7_9606"
    assert item["rnacentral"]["rna_type_field"] == "circRNA"
    assert item["rnacentral"]["gene_name_field"] == "SRP RNA"
    assert item["type_resolution"] == "unresolved"
    assert NATIVE[4:292] not in dry
    assert pilot.run(tmp_path, apply=True) == dry == path.read_text()
    original = path.stat()
    assert pilot.run(tmp_path, apply=True) == dry == path.read_text()
    assert (path.stat().st_ino, path.stat().st_mtime_ns) == (original.st_ino, original.st_mtime_ns)
    assert {p.name for p in tmp_path.iterdir()} == {*pilot.DIGESTS, "comparison.json"}


@pytest.mark.parametrize("name", list(pilot.DIGESTS))
def test_reject_missing_and_changed_archive(tmp_path, monkeypatch, name):
    stage(tmp_path, monkeypatch)
    file = tmp_path / name
    data = file.read_bytes()
    file.unlink()
    with pytest.raises(FileNotFoundError):
        pilot.run(tmp_path, apply=True)
    file.write_bytes(data[:-1])
    with pytest.raises(ValueError, match="SHA-256"):
        pilot.run(tmp_path, apply=True)
    assert not (tmp_path / "comparison.json").exists()


@pytest.mark.parametrize(("change", "error"), [
    ({"version": "2"}, "X01037.1"),
    ({"taxon": "10090"}, "taxon"),
    ({"clan": "CL99999\tMetazoa_SRP\n"}, "clan"),
    ({"member": MEMBER.replace(".1/", ".2/")}, "FASTA"),
    ({"member": MEMBER.replace("5-292", "292-5")}, "FASTA"),
    ({"member": MEMBER.replace("5-292", "6-293")}, "FASTA"),
    ({"member": MEMBER + MEMBER}, "FASTA"),
    ({"member": MEMBER.replace("AAA", "ACA", 1)}, "differs"),
    ({"member": MEMBER.replace("AAA", "ANA", 1)}, "ambiguous"),
    ({"mapping": LINK.replace("9606", "10090")}, "SRPDB"),
    ({"mapping": LINK.replace("478B7", "478B8")}, "SRPDB"),
    ({"mapping": LINK.replace("X01037", "X02067")}, "SRPDB"),
    ({"mapping": LINK + LINK}, "SRPDB"),
    ({"central": CENTRAL.replace("9606", "10090")}, "FASTA"),
    ({"central": CENTRAL + CENTRAL}, "FASTA"),
    ({"central": CENTRAL.replace("GGG", "GAG", 1)}, "placement"),
    ({"central": CENTRAL.replace("UAAA", "CUAAA", 1)}, "boundaries"),
    ({"central": CENTRAL.replace("UAAA", "CCCCUAAA", 1)}, "boundaries"),
])
def test_reject_incompatible_records(tmp_path, monkeypatch, change, error):
    stage(tmp_path, monkeypatch, **change)
    with pytest.raises(ValueError, match=error):
        pilot.run(tmp_path, apply=True)
    assert not (tmp_path / "comparison.json").exists()


def test_reject_overlapping_matches():
    with pytest.raises(ValueError, match="ambiguous"):
        pilot.unique_span("AAAA", "AAA")


def test_preserve_prior_result(tmp_path, monkeypatch):
    stage(tmp_path, monkeypatch)
    path = tmp_path / "comparison.json"
    path.write_text("other result")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(tmp_path, apply=True)
    assert path.read_text() == "other result"
    stage(tmp_path, monkeypatch, version="2")
    with pytest.raises(ValueError, match="X01037.1"):
        pilot.run(tmp_path, apply=True)
    assert path.read_text() == "other result"


# #2, 2026-12-30 UTC. Exercise the private occurrence with the five synthetic files above.
@pytest.fixture
def private_inputs(tmp_path, monkeypatch):
    folder = tmp_path / "private"
    folder.mkdir(mode=0o700)
    stage(folder, monkeypatch)
    for path in folder.iterdir():
        path.chmod(0o600)
    legacy = pilot.run(folder)
    monkeypatch.setattr(occ, "DIRECTORY", folder)
    monkeypatch.setattr(occ, "COMPARISON_SHA256", hashlib.sha256(legacy.encode()).hexdigest())
    return folder


def test_occurrence_roles_and_replay(private_inputs, capsys):
    folder = private_inputs
    path = folder / "occurrence.json"
    before = set(folder.iterdir())
    occ.main([])
    preview = capsys.readouterr().out
    assert set(folder.iterdir()) == before and not path.exists()
    assert NATIVE[5:292] not in preview
    record = json.loads(preview)
    normalized = NATIVE.replace("T", "U")
    sha = pilot.DIGESTS
    assert record == {
        "format_version": 1,
        "comparison_sha256": hashlib.sha256(pilot.run(folder).encode()).hexdigest(),
        "coordinates": "one-based inclusive", "orientation": "as deposited",
        "sequence_normalization": "uppercase ASCII with T replaced by U",
        "ena": {
            "accession": "X01037.1", "length": 303, "taxon": "9606",
            "sequence_sha256": hashlib.sha256(normalized.encode()).hexdigest(),
            "evidence": "deposited sequence", "source_sha256": {pilot.SOURCE: sha[pilot.SOURCE]},
            "assembly": None, "structure_chain": None,
        },
        "rnacentral": {
            "release": "28.0", "urs": "URS00000478B7", "taxon": "9606",
            "species_id": "URS00000478B7_9606", "length": 299,
            "sequence_sha256": hashlib.sha256(normalized[4:].encode()).hexdigest(),
            "srpdb_accession": "Homo.sapi._X01037", "evidence": "species FASTA entry and SRPDB mapping",
            "source_sha256": {pilot.MAPPING: sha[pilot.MAPPING], pilot.SEQUENCES: sha[pilot.SEQUENCES]},
        },
        "family_hit": {
            "release": "15.2", "family": "RF00017", "member": "X01037.1/5-292", "strand": "+",
            "length": 288, "evidence": "Rfam family FASTA membership",
            "sequence_sha256": hashlib.sha256(normalized[4:292].encode()).hexdigest(),
            "source_sha256": {pilot.FAMILY: sha[pilot.FAMILY]},
        },
        "clan": {
            "release": "15.2", "accession": "CL00003", "family_name": "Metazoa_SRP",
            "evidence": "family name in Rfam clan table", "source_sha256": {pilot.CLANS: sha[pilot.CLANS]},
        },
        "placement": {
            "evidence": "exact sequence comparison", "rnacentral_on_ena": [5, 303],
            "rfam_on_ena": [5, 292], "rfam_on_rnacentral": [1, 288],
            "same_extent": False, "uncovered_3prime": 11,
        },
        "rna_type": "unresolved",
        "fold_evidence": {"prediction": None, "experimental_observation": None},
    }
    occ.main(["--apply"])
    assert path.read_text() == preview and path.stat().st_mode & 0o777 == 0o600
    inode, modified = path.stat().st_ino, path.stat().st_mtime_ns
    occ.main(["--check"])
    occ.main(["--apply"])
    assert capsys.readouterr().out == preview * 3
    assert path.read_text() == preview and set(folder.iterdir()) == before | {path}
    assert (path.stat().st_ino, path.stat().st_mtime_ns) == (inode, modified)


@pytest.mark.parametrize(("section", "key", "value"), [
    ("rnacentral", "urs", "other"), ("rnacentral", "release", "29.0"),
    ("rnacentral", "taxon", "10090"), ("rnacentral", "sequence_sha256", "0" * 64),
    ("ena", "accession", "X01037.2"), ("ena", "assembly", "inferred"),
    ("ena", "structure_chain", "A"), ("family_hit", "family", "CL00003"),
    ("family_hit", "release", "15.0"), ("family_hit", "strand", "-"),
    ("family_hit", "evidence", "experimental structure"), ("family_hit", "source_sha256", {}),
    ("placement", "rfam_on_ena", [1, 288]), ("placement", "rfam_on_rnacentral", [5, 292]),
    ("placement", "same_extent", True), ("placement", "same_extent", 0),
    ("fold_evidence", "prediction", "inferred"), ("fold_evidence", "experimental_observation", "2ERR"),
    (None, "coordinates", "zero-based"), (None, "rna_type", "circRNA"), (None, "trait", "assigned"),
])
def test_unsupported_occurrence_claim(private_inputs, section, key, value):
    path = private_inputs / "occurrence.json"
    data = occ.run(private_inputs, apply=True)
    (data if section is None else data[section])[key] = value
    changed = occ.encode(data)
    path.write_bytes(changed)
    with pytest.raises(ValueError, match="differs"):
        occ.main(["--check"])
    with pytest.raises(ValueError, match="conflicting"):
        occ.main(["--apply"])
    assert path.read_bytes() == changed


@pytest.mark.parametrize("name", list(pilot.DIGESTS))
def test_check_requires_intact_sources(private_inputs, name):
    path = private_inputs / "occurrence.json"
    occ.run(private_inputs, apply=True)
    original = path.read_bytes()
    (private_inputs / name).write_bytes(b"new bytes")
    with pytest.raises(ValueError, match="SHA-256"):
        occ.main(["--check"])
    assert path.read_bytes() == original


def test_reject_requalified_source_before_save(private_inputs, monkeypatch):
    stage(private_inputs, monkeypatch, central=CENTRAL.replace("test description", "new label"))
    with pytest.raises(ValueError, match="original family comparison"):
        occ.main(["--apply"])
    assert not (private_inputs / "occurrence.json").exists()


def workspace_snapshot(folder):
    """Compare file identity and contents without following links or counting reads."""
    snapshot = {}
    for path in [folder, *folder.iterdir()]:
        info = path.lstat()
        payload = None
        if path.is_symlink():
            payload = path.readlink()
        elif path.is_file():
            payload = path.read_bytes()
        snapshot[path] = (info.st_ino, info.st_mode, info.st_mtime_ns, info.st_ctime_ns, payload)
    return snapshot


def assert_private_refusal(folder, mode, reason):
    # Make an in-place rewrite of identical bytes visible even on coarse clocks.
    for path in [folder, *folder.iterdir()]:
        if not path.is_symlink():
            os.utime(path, (1, 1))
    before = workspace_snapshot(folder)
    with pytest.raises(ValueError, match=reason):
        occ.main([mode])
    assert workspace_snapshot(folder) == before


# Inputs must be private on both first use and replay. Only replay has an output to inspect.
FILE_CASES = [(name, saved) for name in pilot.DIGESTS for saved in (False, True)]
FILE_CASES.append(("occurrence.json", True))


@pytest.mark.parametrize(("name", "saved"), FILE_CASES)
@pytest.mark.parametrize("mode", ["--apply", "--check"])
@pytest.mark.parametrize("dangling", [False, True])
def test_refuse_symlink(private_inputs, name, saved, mode, dangling):
    if saved:
        occ.run(private_inputs, apply=True)
    path = private_inputs / name
    if dangling:
        path.unlink()
        path.symlink_to(private_inputs / "missing")
    else:
        target = path.rename(private_inputs / "valid")
        path.symlink_to(target)
    assert_private_refusal(private_inputs, mode, "private regular file")


@pytest.mark.parametrize("mode", ["--apply", "--check"])
@pytest.mark.parametrize(("name", "saved"), FILE_CASES)
@pytest.mark.parametrize("permissions", [0o640, 0o620, 0o610, 0o604, 0o602, 0o601, 0o644])
def test_refuse_exposed_file(private_inputs, mode, name, saved, permissions):
    if saved:
        occ.run(private_inputs, apply=True)
    (private_inputs / name).chmod(permissions)
    assert_private_refusal(private_inputs, mode, "private regular file")


@pytest.mark.parametrize("mode", ["--apply", "--check"])
@pytest.mark.parametrize("permissions", [0o740, 0o720, 0o710, 0o704, 0o702, 0o701, 0o750, 0o705, 0o755])
@pytest.mark.parametrize("existing", [False, True])
def test_refuse_insufficiently_private_workspace(private_inputs, mode, permissions, existing):
    if existing:
        occ.run(private_inputs, apply=True)
    private_inputs.chmod(permissions)
    assert_private_refusal(private_inputs, mode, "private staging")


def test_check_cannot_create_or_repair(private_inputs):
    with pytest.raises(FileNotFoundError):
        occ.main(["--check"])
    for args in (["--apply", "--check"], ["--app"]):
        with pytest.raises(SystemExit):
            occ.main(args)
    with pytest.raises(ValueError, match="either"):
        occ.run(private_inputs, apply=True, check=True)
    assert not (private_inputs / "occurrence.json").exists()
