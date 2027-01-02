"""Exercise #432 candidate screening on invented polymers, 2027-01-02 UTC."""

import hashlib

import pytest

from scripts.adhoc import screen_partner_candidates as candidates


def synthetic(pdb):
    # Deliberately use different artificial prefixes for the shared segments.
    if pdb == "6DNH":
        pmid = "29208711"
        chains = [
            ("1", "A", "A", "Q10570", "?", "K" * 1443, 1, 1),
            ("2", "B", "B", "Q9C0J8", "?", "R" * 15 + "L" * 572, 16, 1),
            ("3", "C", "C", "O95639", "O95639-2", "R" + "V" * 244, 2, 1),
            ("4", "D", "E", pdb, "?", "G" * 7 + "AAUAAA" + "G" * 4, 1, -6),
        ]
    elif pdb == "8E3I":
        pmid = "36130077"
        chains = [
            ("1", "A", "A", "Q10570", "?", "K" * 1443, 1, 1),
            ("2", "B", "C", "O95639", "O95639-2", "K" + "V" * 244, 2, 1),
            ("3", "C", "E", pdb, "?", "G" + "AUUAAA" + "G" * 4, 1, 0),
            ("4", "D", "B", "Q9C0J8", "?", "L" * 572, 1, 1),
        ]
    else:
        assert pdb == "3MDI"
        pmid = "20479262"
        chains = [
            ("1", "AB", "AB", "O43809", "?", "F" * 227, 1, 1),
            ("2", "C", "C", pdb, "?", "UGUACC", 1, 1),
        ]

    cif = {}

    def add(category, fields, *values):
        for field, value in zip(fields.split(), values, strict=True):
            cif.setdefault(f"_{category}.{field}", []).append(str(value))

    add("entry", "id", pdb)
    add("citation", "id pdbx_database_id_PubMed", "primary", pmid)
    for entity, labels, authors, accession, isoform, sequence, first, offset in chains:
        rna = accession == pdb
        add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can", entity, "polyribonucleotide" if rna else "polypeptide(L)",
            ",".join(authors), sequence, sequence)
        add("struct_ref", "id db_name pdbx_db_accession pdbx_db_isoform entity_id",
            entity, "PDB" if rna else "UNP", accession, isoform, entity)
        for label, author in zip(labels, authors, strict=True):
            add("atom_site", "label_entity_id label_asym_id auth_asym_id", entity, label, author)
            add("struct_ref_seq", "ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg seq_align_end "
                "pdbx_db_accession db_align_beg db_align_end",
                entity, pdb, author, first, len(sequence), accession, offset, offset + len(sequence) - first)
    return cif


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    folder = tmp_path.resolve() / "candidates"
    folder.mkdir(mode=0o700)
    deposits = {}
    for file in candidates.DIGESTS:
        pdb = file[:4].upper()
        data = pdb.encode()
        deposits[data] = synthetic(pdb)
        (folder / file).write_bytes(data)
        (folder / file).chmod(0o600)
        monkeypatch.setitem(candidates.DIGESTS, file, hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(candidates, "read_cif", deposits.__getitem__)
    monkeypatch.setattr(candidates, "DIRECTORY", folder)
    return folder, deposits


def test_read_only_screen(workspace, capsys):
    folder, _ = workspace
    before = {p: (p.stat().st_ino, p.read_bytes()) for p in folder.iterdir()}
    result = candidates.run(folder)
    assert result["motif_starts"] == {
        "6DNH": {"AAUAAA": [8], "AUUAAA": [], "UGUA": []},
        "8E3I": {"AAUAAA": [], "AUUAAA": [2], "UGUA": []},
        "3MDI": {"AAUAAA": [], "AUUAAA": [], "UGUA": [1]},
    }
    assert result["identical_aligned_segments"] == {"Q10570": True, "Q9C0J8": True, "O95639-2": True}
    candidates.main([])
    assert capsys.readouterr().out == f"{result}\n"
    with pytest.raises(SystemExit):
        candidates.main(["--apply"])
    assert before == {p: (p.stat().st_ino, p.read_bytes()) for p in folder.iterdir()}


@pytest.mark.parametrize("offset", [0, -1])
def test_aligned_endpoints_and_changed_motif(workspace, offset):
    folder, deposits = workspace
    for suffix in ("", "_can"):
        sequences = deposits[b"8E3I"]["_entity_poly.pdbx_seq_one_letter_code" + suffix]
        protein = list(sequences[3])
        protein[offset] = "Q"
        sequences[3] = "".join(protein)
        sequences[2] = "G" * 5 + "AAUAAA"
    result = candidates.run(folder)
    assert result["identical_aligned_segments"] == {"Q10570": True, "Q9C0J8": False, "O95639-2": True}
    assert result["motif_starts"]["8E3I"] == {"AAUAAA": [6], "AUUAAA": [], "UGUA": []}


@pytest.mark.parametrize("field,index,value", [
    ("entry.id", 0, "6DNH"), ("citation.pdbx_database_id_PubMed", 0, "29208711"),
    ("struct_ref.pdbx_db_isoform", 1, "?"), ("struct_ref.entity_id", 1, "4"),
    ("struct_ref_seq.seq_align_beg", 3, "16"), ("struct_ref_seq.db_align_beg", 2, "1"),
    ("atom_site.label_asym_id", 1, "C"), ("atom_site.auth_asym_id", 3, "D"),
    ("entity_poly.pdbx_seq_one_letter_code_can", 2, "A" * 11),
])
def test_bad_metadata(field, index, value):
    cif = synthetic("8E3I")
    column = cif["_" + field]
    assert column[index] != value
    column[index] = value
    with pytest.raises(ValueError):
        candidates.screen(cif, "8E3I")


def test_missing_second_copy():
    cif = synthetic("3MDI")
    for name, values in cif.items():
        if name.startswith("_struct_ref_seq."):
            values.pop(1)
    with pytest.raises(ValueError, match="struct_ref_seq"):
        candidates.screen(cif, "3MDI")


def test_changed_archive_stops_before_output(workspace, capsys):
    folder, _ = workspace
    (folder / "3mdi-v1-2.cif.gz").write_bytes(b"drift")
    with pytest.raises(ValueError, match="SHA-256"):
        candidates.main([])
    assert not capsys.readouterr().out
