"""Offline #51 controls (2026-12-27 UTC) using artificial strings and temporary archive files."""

import gzip
import hashlib
import json

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from scripts.adhoc import verify_family_interval as pilot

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
