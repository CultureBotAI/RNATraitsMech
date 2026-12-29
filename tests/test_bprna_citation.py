"""Exercise #124 using synthetic inert archive members and citation fields, 2026-12-29 UTC."""

import hashlib
import io
import json
import struct
import sys
import zlib

import pytest

from scripts.adhoc import extract_bprna_citation as archive
from scripts.adhoc import verify_bprna as pilot
from scripts.adhoc import verify_bprna_citation as citation


def digest(data):
    return hashlib.sha256(data).hexdigest()


def member(data, name="test.txt"):
    filename = f"Load_bpRNA_1m_Perl /{name}".encode()
    compressed = zlib.compress(data, wbits=-15)
    header = b"PK\x03\x04\x14\x00\x08\x00\x08\x00" + bytes(16)
    head = header + struct.pack("<HH", len(filename), 16) + filename + bytes(16)
    trailer = struct.pack("<4sIII", b"PK\x07\x08", zlib.crc32(data), len(compressed), len(data))
    return head + compressed + trailer


def test_inflate_only_pinned_member():
    chunk = member(b"example")
    assert archive.inflate(chunk, "test.txt", len(chunk), digest(chunk)) == b"example"
    for bad in (b"", chunk[:-1], chunk + b"x", b"x" + chunk[1:]):
        with pytest.raises(ValueError, match="SHA-256"):
            archive.inflate(bad, "test.txt", len(chunk), digest(chunk))
    with pytest.raises(ValueError, match="header"):
        archive.inflate(chunk, "wrong.txt", len(chunk), digest(chunk))
    broken = chunk[:-1] + b"x"
    with pytest.raises(ValueError, match="descriptor"):
        archive.inflate(broken, "test.txt", len(broken), digest(broken))


def loader(*, transpose=False):
    names = [f"f{i}" for i in range(27)]
    names[:2] = ["rna_ID", "rna_Name"]
    names[12], names[14] = "rna_OriginName", "rna_OriginURL"
    names[13], names[15] = citation.CITATION
    if transpose:
        names[13], names[15] = names[15], names[13]
    names[20] = "rna_CreationDate"
    variables = ["$" + name for name in names]
    values = ", ".join(["?"] * 20 + ["NOW()"] + ["?"] * 4)
    lines = [""] * 70
    lines[58] = f'my $c1 = $db->prepare("INSERT INTO RNA ({",".join(names)}) VALUES ({values})");'
    lines[60] = f'my({",".join(variables)})=split/\\t/;'
    lines[69] = f'$c1->execute({",".join(variables[:20] + variables[21:])});'
    return "\n".join(lines)


def test_transposed_loader_fields_even_when_all_three_lists_agree():
    altered = loader(transpose=True)
    original = loader().splitlines()
    lines = altered.splitlines()
    for index, prefix in ((58, ""), (60, "$"), (69, "$")):
        expected = original[index].split(",")
        expected[13], expected[15] = expected[15], expected[13]
        assert lines[index].split(",") == expected
        assert expected[13] == prefix + "rna_OriginPubMedCentralID"
        assert expected[15] == prefix + "rna_OriginPubMedID"
    with pytest.raises(ValueError, match="input order"):
        citation.loader_fields(altered)


def test_static_field_order_and_broken_statement():
    fields = citation.loader_fields(loader())
    assert (fields[13], fields[15]) == citation.CITATION
    for old, new in [
        ("rna_OriginPubMedID", "other"), ("$rna_OriginPubMedCentralID", "$other"),
        ("NOW()", "?"), ("NOW()", "NOW(), ?, ?"), ("$f26);", "$f26,$f27);"),
        ("execute", "other"), ("prepare", "other"), ("split", "other"),
    ]:
        assert old in loader()
        with pytest.raises(ValueError):
            citation.loader_fields(loader().replace(old, new, 1))


def table_header():
    names = [f"f{i}" for i in range(27)]
    names[:2] = ["#rna_ID", "rna_Name"]
    names[12:16] = ["rna_OriginName", citation.CITATION[0], "rna_OriginURL", citation.CITATION[1]]
    names[20] = "NOW()"
    return ("\t".join(names) + "\n").encode()


def input_line():
    return b"1\tbpRNA_PDB_9\t" + b"private\t" * 24 + b"other\r\n"


def test_transposed_table_header():
    names = table_header().split(b"\t")
    names[13], names[15] = names[15], names[13]
    assert (names[13], names[15]) == (b"rna_OriginPubMedCentralID", b"rna_OriginPubMedID")
    header = b"\t".join(names)
    with pytest.raises(ValueError, match="citation columns"):
        archive.select_row(header + input_line())


@pytest.mark.parametrize("copies", [0, 1, 2])
def test_one_exact_identifier(copies):
    target = input_line()
    data = table_header() + b"2\tbpRNA_PDB_90\tother\n" + target * copies
    if copies == 1:
        assert archive.select_row(data) == target
    else:
        with pytest.raises(ValueError, match="one"):
            archive.select_row(data)


@pytest.mark.parametrize("mode", ["loader", "table"])
def test_private_extraction(tmp_path, monkeypatch, capsys, mode):
    target = input_line()
    raw = table_header() + target if mode == "table" else target
    chunk = member(raw, "bpRNATable.txt" if mode == "table" else "loadbpRNA_1m_Data.pl")
    monkeypatch.setattr(archive, "DIRECTORY", tmp_path)
    monkeypatch.setattr(archive, mode.upper() + "_SIZE", len(chunk))
    monkeypatch.setattr(archive, mode.upper() + "_SHA256", digest(chunk))
    path = tmp_path / ("perl-row.tsv" if mode == "table" else "loader.pl.txt")

    def invoke(*args):
        monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(chunk)))
        monkeypatch.setattr(sys, "argv", ["extract", mode, *args])
        archive.main()
        assert "private" not in capsys.readouterr().out

    invoke()
    assert not path.exists()
    invoke("--apply")
    assert path.read_bytes() == target
    assert path.stat().st_mode & 0o777 == 0o600
    inode = path.stat().st_ino
    invoke("--apply")
    assert path.stat().st_ino == inode
    path.write_bytes(b"existing")
    with pytest.raises(ValueError, match="conflicting"):
        invoke("--apply")
    assert path.read_bytes() == b"existing"


@pytest.mark.parametrize("bad", [
    table_header().replace(b"rna_OriginPubMedID", b"other") + input_line(),
    table_header().replace(b"rna_OriginPubMedCentralID", b"other") + input_line(),
    table_header() + b"1\tbpRNA_PDB_9\tshort\n",
    table_header() + b"1\tother\tbpRNA_PDB_9\n",
])
def test_header_and_row_shape(bad):
    with pytest.raises(ValueError):
        archive.select_row(bad)


def perl_row(**changes):
    names = citation.loader_fields(loader())
    values = {"rna_ID": "1", **pilot.CATALOGUE, **changes}
    return "\t".join(values.get(name, "private") for name in names) + "\n"


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    # #122 tests exercise the full RCSB citation validator. Isolate the field comparison here.
    def primary(entry, origin):
        assert origin == "1AM0"
        return {"pdbx_database_id_PubMed": 8700212, "pdbx_database_id_DOI": "10.1038/382183a0"}

    monkeypatch.setattr(pilot, "check_entry", primary)
    original = tmp_path / "original"
    original.mkdir()
    fields = {"rna_ID": "1", **pilot.CATALOGUE}
    values = ",".join(repr(value) for value in fields.values())
    sql = f"INSERT INTO RNA ({','.join(fields)}) VALUES ({values});\n"
    entry = json.dumps({"rcsb_entry_info": {"deposited_polymer_monomer_count": 40}})
    for name, data in (("catalogue.txt", sql), ("entry.json", entry)):
        (original / name).write_bytes(data.encode())
        monkeypatch.setitem(pilot.DIGESTS, name, digest(data.encode()))
    for name, data in (("loader.pl.txt", loader()), ("perl-row.tsv", perl_row())):
        path = tmp_path / name
        path.write_bytes(data.encode())
        path.chmod(0o600)
        monkeypatch.setitem(citation.DIGESTS, name, digest(data.encode()))
    return original, tmp_path


def test_preserve_literal_fields_and_prior_assessment(inputs):
    original, directory = inputs
    prior = original / "assessment.json"
    prior.write_bytes(b"prior")
    out = directory / "assessment.json"
    result = citation.run(*inputs)
    assert not out.exists()
    assert result["sql_fields"] == result["perl_input_by_declared_order"] == {
        "rna_OriginPubMedID": "NA", "rna_OriginPubMedCentralID": "8700212"
    }
    assert result["catalogue_publication_fields"] == "unresolved (#124)"
    assert result["position_mapping"] == "unresolved (#123)"
    assert result["web_field_binding"] == "unverified"
    assert result["independent_studies"] == 1
    assert result["rcsb_primary_pmid"] == 8700212
    assert "private" not in json.dumps(result)
    assert citation.run(*inputs, apply=True) == json.loads(out.read_bytes()) == result
    before = out.stat().st_ino
    assert out.stat().st_mode & 0o777 == 0o600
    assert citation.run(*inputs, apply=True) == result
    assert out.stat().st_ino == before
    out.write_bytes(b"existing")
    with pytest.raises(ValueError, match="conflicting"):
        citation.run(*inputs, apply=True)
    assert out.read_bytes() == b"existing"
    assert prior.read_bytes() == b"prior"


@pytest.mark.parametrize("change", [
    {"rna_ID": "2"}, {"rna_Name": "bpRNA_PDB_90"}, {"rna_OriginName": "other"},
    {"rna_OriginURL": "other"}, {"rna_OriginPubMedID": "8700212", "rna_OriginPubMedCentralID": "NA"},
    {"rna_OriginPubMedCentralID": "NA"},
])
def test_reject_other_identity_and_repaired_fields(inputs, change):
    sql, entry = pilot.read_inputs(inputs[0])
    with pytest.raises(ValueError):
        citation.assess(sql, entry, loader(), perl_row(**change))


@pytest.mark.parametrize("name", [
    "loader.pl.txt", "perl-row.tsv", "original/entry.json", "original/catalogue.txt",
])
def test_no_result_for_changed_or_missing_source(inputs, name):
    path = inputs[1] / name
    path.write_bytes(b"changed")
    with pytest.raises(ValueError, match="SHA-256"):
        citation.run(*inputs, apply=True)
    path.unlink()
    with pytest.raises(FileNotFoundError):
        citation.run(*inputs, apply=True)
    assert not (inputs[1] / "assessment.json").exists()
