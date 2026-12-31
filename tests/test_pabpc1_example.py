"""Synthetic 1CVJ-shaped data exercise only the #328 checks, 2026-12-31 UTC."""

import gzip
import hashlib
import io
import json

import pytest
from Bio.PDB import MMCIFIO

from scripts.adhoc import verify_pabpc1_example as checker


@pytest.fixture
def cif(monkeypatch):
    """Use invented sequences, one zero-only position, one mixed site and missing ends."""
    monkeypatch.setattr(checker, "RNA_MONOMER", "U")
    data = {}

    def add(category, fields, *values):
        for field, value in zip(fields.split(), values, strict=True):
            data.setdefault(f"_{category}.{field}", []).append(str(value))

    add("entry", "id", "1CVJ")
    add("exptl", "method", "X-RAY DIFFRACTION")
    add("refine", "ls_d_res_high", "2.6")
    add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        "Structure model", 2, 0, "2024-05-29")
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
        "primary", checker.PMID, checker.DOI.upper(), checker.TITLE)
    for row in ("1 polymer syn", "2 polymer man", "3 non-polymer syn", "4 water nat"):
        add("entity", "id type src_method", *row.split())
    add("entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", 2, 9606)
    for row in ("1 UNP P11940 2 ?", "2 PDB 1CVJ 1 ?"):
        add("struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform", *row.split())

    add("pdbx_struct_oper_list", "id type", 1, "identity operation")
    add("pdbx_entity_nonpoly", "entity_id comp_id", 3, "AMP")
    add("pdbx_entity_nonpoly", "entity_id comp_id", 4, "HOH")
    fields = ("pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id "
              "label_seq_id auth_seq_id pdbx_PDB_ins_code label_comp_id auth_comp_id "
              "label_atom_id auth_atom_id occupancy group_PDB label_alt_id Cartn_x Cartn_y Cartn_z")
    groups = ("A,I,U,DA", "B,J,Q,Y,EA", "C,K,R,Z,FA", "D,L,V,AA,GA",
              "E,M,S,BA,HA", "F,N,W,IA", "G,O,T,JA", "H,P,X,CA,KA")
    for index, group in enumerate(groups, 1):
        add("pdbx_struct_assembly", "id details oligomeric_count", index, "author_defined_assembly", 2)
        add("pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list", index, 1, group)
        for j, label in enumerate(group.split(",")[2:]):
            entity, mon = (3, "AMP") if j == 0 else (4, "HOH")
            add("struct_asym", "id entity_id", label, entity)
            add("atom_site", fields, 1, entity, label, "A", ".", 200, "?", mon, mon, "O", "O", 1,
                "HETATM", ".", 1, 2, 3)

    flags = ("PDB_model_num polymer_flag occupancy_flag auth_asym_id auth_comp_id auth_seq_id "
             "PDB_ins_code label_asym_id label_comp_id label_seq_id")
    for entity, kind, labels, authors, sequence, mon, atom, ref, accession in (
        (1, "polyribonucleotide", "ABCDEFGH", "MNOPQRST", "U" * 11, "U", "P", 2, "1CVJ"),
        (2, "polypeptide(L)", "IJKLMNOP", "ABCDEFGH", "M" * 190, "MET", "CA", 1, "P11940"),
    ):
        end = len(sequence)
        add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can pdbx_target_identifier",
            entity, kind, ",".join(authors), sequence, sequence, "?")
        for pos in range(1, end + 1):
            add("entity_poly_seq", "entity_id num mon_id", entity, pos, mon)
        for label, author in zip(labels, authors, strict=True):
            add("struct_asym", "id entity_id", label, entity)
            add("struct_ref_seq", "ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg seq_align_end "
                "pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg pdbx_auth_seq_align_end",
                ref, "1CVJ", author, 1, end, accession, 1, end, 1, end)
            for pos in range(1, end + 1):
                missing = (entity == 1 and pos == end) or (label == "P" and pos == 110)
                auth = ("?", "?", "?") if missing else (pos, mon, mon)
                add("pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                    "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code",
                    label, entity, pos, mon, pos, *auth, author, ".")
                residue = (author, mon, pos, "?", label, mon, pos)
                if missing:
                    add("pdbx_unobs_or_zero_occ_residues", flags, 1, "Y", 1, *residue)
                    continue
                zero = label == "A" and pos in (1, 2)
                if zero and pos == 1:
                    add("pdbx_unobs_or_zero_occ_residues", flags, 1, "Y", 0, *residue)
                elif zero:
                    add("pdbx_unobs_or_zero_occ_atoms", flags + " auth_atom_id label_atom_id",
                        1, "Y", 0, *residue, atom, atom)
                if label == "P" and pos == 109:
                    add("pdbx_unobs_or_zero_occ_atoms", flags + " auth_atom_id label_atom_id",
                        1, "Y", 1, *residue, "CB", "CB")
                atoms = [(atom, 0 if zero else 1)]
                if label == "A" and pos == 2:
                    atoms.append(("N9", 1))
                for name, occupancy in atoms:
                    add("atom_site", fields, 1, entity, label, author, pos, pos, "?", mon, mon,
                        name, name, occupancy, "ATOM", ".", 1.0, 2.0, -1.0)
    return data


@pytest.fixture
def entry():
    return {
        "primaryAccession": "P11940", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"taxonId": 9606}, "genes": [{"geneName": {"value": "PABPC1"}}],
        "entryAudit": {"entryVersion": 274, "sequenceVersion": 2},
        "sequence": {"length": 636, "value": "M" * 190 + "G" * 446},
        "comments": [{"commentType": "ALTERNATIVE PRODUCTS", "isoforms": [
            {"isoformIds": ["P11940-1"], "isoformSequenceStatus": "Displayed"}
        ]}],
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1CVJ", "properties": [
            {"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "2.60 A"},
            {"key": "Chains", "value": "A/B/C/D/E/F/G/H=1-190"},
        ]}],
        "references": [{"referencePositions": ["X-RAY CRYSTALLOGRAPHY"], "citation": {
            "title": checker.TITLE, "citationCrossReferences": [
                {"database": "PubMed", "id": checker.PMID}, {"database": "DOI", "id": checker.DOI},
            ],
        }}],
    }


@pytest.fixture
def workspace(tmp_path, monkeypatch, entry, cif):
    return stage(tmp_path, monkeypatch, entry, cif)


def stage(tmp_path, monkeypatch, entry, cif):
    path = tmp_path.resolve() / "private"
    path.mkdir(mode=0o700)
    abstract = (f"---\nreference_id: PMID:{checker.PMID}\ndoi: {checker.DOI}\ntitle: {checker.TITLE}\n"
                "content_type: abstract_only\nextractor_version: 1\n---\n## Content\n"
                "Test cocrystal structure of human poly(A)-binding protein / RRM1/2 / polyadenylate RNA")
    writer, stream = MMCIFIO(), io.StringIO()
    writer.set_dict({"data_": "1CVJ", **cif})
    writer.save(stream)
    body = json.dumps(entry).encode()
    inputs = {checker.ARTICLE: abstract.encode(), checker.UNIPROT: body,
              checker.PDB: gzip.compress(stream.getvalue().encode())}
    for name, data in inputs.items():
        (path / name).write_bytes(data)
        (path / name).chmod(0o600)
        monkeypatch.setitem(checker.DIGESTS, name, hashlib.sha256(data).hexdigest())
    release = b"x-uniprot-release: test_release\r\n"
    header = b"HTTP/2 200\r\n" + release + b"x-uniprot-release-date: other\r\n\r\n"
    (path / checker.HEADER).write_bytes(header)
    (path / checker.HEADER).chmod(0o600)
    monkeypatch.setattr(checker, "HEADER_SHA256", hashlib.sha256(header).hexdigest())
    monkeypatch.setattr(checker, "RELEASE_AND_BODY", hashlib.sha256(release + body).hexdigest())
    return path


def test_one_observation(workspace):
    preview = checker.run(workspace)
    output = workspace / "assessment.json"
    assert not output.exists()
    assert set(preview) == {"format_version", "example"}
    example = preview["example"]
    assert example["rna"]["transcript"] is example["rna"]["taxon"] is None
    assert example["assayed_protein"]["assayed_isoform"] is None
    assert example["assayed_protein"]["matched_residues"] == 190
    assert example["protein_reference"]["release"] == "test_release"
    for role, field, sequence in (
        ("rna", "sequence_sha256", "U" * 11), ("assayed_protein", "segment_sha256", "M" * 190),
        ("protein_reference", "sequence_sha256", "M" * 190 + "G" * 446),
    ):
        assert example[role][field] == hashlib.sha256(sequence.encode()).hexdigest()
        assert sequence not in json.dumps(example)
    copies = example["assemblies"]
    assert len(copies) == 8
    assert copies[0]["rna"] == {
        "author_chain": "M", "label_chain": "A", "with_coordinates": [[1, 10]],
        "zero_only": [[1, 1]], "mixed_occupancy": [[2, 2]], "any_positive_occupancy": [[2, 10]],
        "missing": [[11, 11]], "with_unobserved_atoms": [],
    }
    assert copies[-1]["protein"]["with_unobserved_atoms"] == [[109, 109]]
    assert copies[-1]["protein"]["with_coordinates"] == [[1, 109], [111, 190]]
    assert checker.run(workspace, apply=True) == preview
    inode = output.stat().st_ino
    assert checker.run(workspace, apply=True) == preview
    assert output.stat().st_ino == inode and output.read_bytes() == checker.encoded(preview)
    output.write_bytes(b"prior")
    with pytest.raises(ValueError, match="conflicting"):
        checker.run(workspace, apply=True)
    assert output.read_bytes() == b"prior"


@pytest.mark.parametrize("name", tuple(checker.DIGESTS))
def test_missing_or_swapped_source(workspace, name):
    source = workspace / name
    source.unlink()
    with pytest.raises(FileNotFoundError):
        checker.run(workspace, apply=True)
    other = next(file for file in checker.DIGESTS if file != name)
    source.write_bytes((workspace / other).read_bytes())
    source.chmod(0o600)
    with pytest.raises(ValueError, match="SHA-256"):
        checker.run(workspace, apply=True)
    assert not (workspace / "assessment.json").exists()


@pytest.mark.parametrize(("field", "value"), [
    ("entry.id", "2ERR"), ("citation.pdbx_database_id_PubMed", "16362037"),
    ("pdbx_audit_revision_history.major_revision", "1"),
    ("entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id", "0"),
    ("entity_poly.pdbx_seq_one_letter_code_can", "M" * 189), ("entity_poly_seq.mon_id", "ARG"),
    ("struct_ref_seq.db_align_end", "189"), ("struct_ref_seq.pdbx_strand_id", "P"),
    ("pdbx_poly_seq_scheme.pdb_strand_id", "P"), ("pdbx_struct_assembly_gen.asym_id_list", "H,O"),
    ("pdbx_struct_assembly_gen.oper_expression", "2"), ("pdbx_struct_assembly_gen.assembly_id", "7"),
    ("atom_site.label_seq_id", "189"), ("atom_site.auth_asym_id", "G"),
    ("atom_site.Cartn_x", "?"), ("atom_site.Cartn_y", "nan"), ("atom_site.Cartn_z", "inf"),
    ("atom_site.label_alt_id", "B"), ("atom_site.group_PDB", "HETATM"),
    ("pdbx_entity_nonpoly.comp_id", "AMP"), ("pdbx_struct_assembly_gen.asym_id_list", "H,P,U,CA,KA"),
    ("atom_site.occupancy", "nan"), ("atom_site.occupancy", "0"),
    ("pdbx_unobs_or_zero_occ_atoms.label_seq_id", "110"),
    ("pdbx_unobs_or_zero_occ_residues.auth_seq_id", "109"),
])
def test_inconsistent_deposit(cif, entry, field, value):
    cif["_" + field][-1] = value
    with pytest.raises(ValueError):
        rna, segment = checker.polymers(cif, checker.reference(entry))
        checker.assemblies(cif, checker.coverage(cif, rna, segment))


def test_wrong_protein_or_study(cif, entry):
    with pytest.raises(ValueError, match="deposited"):
        checker.polymers(cif, "G" * 636)
    entry["references"][0]["referencePositions"] = ["PREFERENCE"]
    with pytest.raises(ValueError, match="citation"):
        checker.reference(entry)
    entry["entryAudit"]["sequenceVersion"] = 3
    with pytest.raises(ValueError, match="displayed"):
        checker.reference(entry)


def test_abstract_must_describe_the_complex(workspace):
    text = (workspace / checker.ARTICLE).read_bytes()
    for field in (b"10499800", b"RRM1/2", b"polyadenylate RNA", b"## Content"):
        with pytest.raises(ValueError):
            checker.check_article(text.replace(field, b"unknown"))
    with pytest.raises(ValueError, match="abstract"):
        checker.check_article(text.replace(b"extractor_version: 1", b"extractor_version: 2"))


def test_invalid_atom_rows(cif, entry):
    rna, protein = checker.polymers(cif, checker.reference(entry))
    for axis in ("Cartn_x", "Cartn_y", "Cartn_z"):
        col = "_atom_site." + axis
        cells = cif.pop(col)
        with pytest.raises(KeyError, match=axis):
            checker.coverage(cif, rna, protein)
        cif[col] = cells
    cif["_atom_site.Cartn_x"][cif["_atom_site.occupancy"].index("0")] = "."
    with pytest.raises(ValueError):
        checker.coverage(cif, rna, protein)


def test_wrong_whole_residue_flag(cif, entry):
    rna, protein = checker.polymers(cif, checker.reference(entry))
    cif["_pdbx_unobs_or_zero_occ_residues.occupancy_flag"][0] = "1"
    with pytest.raises(ValueError, match="residues"):
        checker.coverage(cif, rna, protein)


def test_contradictory_exception(cif, entry):
    rna, protein = checker.polymers(cif, checker.reference(entry))
    for field in ("label_atom_id", "auth_atom_id"):
        cif["_pdbx_unobs_or_zero_occ_atoms." + field][-1] = "CA"
    with pytest.raises(ValueError, match="Unobserved"):
        checker.coverage(cif, rna, protein)


def test_wrong_monomer_and_alignment_difference(cif, entry, monkeypatch):
    sequence = checker.reference(entry)
    with monkeypatch.context() as patch:
        patch.setattr(checker, "RNA_MONOMER", "A")
        with pytest.raises(ValueError, match="deposited"):
            checker.polymers(cif, sequence)
    cif["_struct_ref_seq_dif.details"] = ["expression tag"]
    with pytest.raises(ValueError, match="differences"):
        checker.polymers(cif, sequence)


def test_receipt_only(workspace, monkeypatch, capsys):
    monkeypatch.setattr(checker, "DIRECTORY", workspace)
    checker.main([])
    receipt = capsys.readouterr().out
    destination = workspace / "assessment.json"
    assert not destination.exists()
    with pytest.raises(SystemExit):
        checker.main(["--app"])
    assert not destination.exists()
    checker.main(["--apply"])
    data = destination.read_bytes()
    assert receipt == capsys.readouterr().out
    digest = hashlib.sha256(data).hexdigest()
    assert receipt == f"Verified one 1CVJ example, {len(data)} bytes, SHA-256 {digest}\n"


def test_header_required_and_pinned(workspace):
    header = workspace / checker.HEADER
    header.write_bytes(header.read_bytes().replace(b"other", b"changed"))
    with pytest.raises(ValueError, match="header block"):
        checker.run(workspace, apply=True)
    header.unlink()
    with pytest.raises(FileNotFoundError):
        checker.run(workspace, apply=True)
    assert not (workspace / "assessment.json").exists()


@pytest.mark.parametrize("replacement", [b"", b"x-uniprot-release: changed\r\n",
                                         b"x-uniprot-release: test_release\r\n" * 2])
def test_release_binding(workspace, monkeypatch, replacement):
    header = workspace / checker.HEADER
    changed = header.read_bytes().replace(b"x-uniprot-release: test_release\r\n", replacement)
    header.write_bytes(changed)
    monkeypatch.setattr(checker, "HEADER_SHA256", hashlib.sha256(changed).hexdigest())
    with pytest.raises(ValueError, match="release header"):
        checker.run(workspace, apply=True)
    assert not (workspace / "assessment.json").exists()


def test_unexpected_unobserved_rna_atom(tmp_path, monkeypatch, entry, cif):
    # A second exception for label A position 2 names an absent atom.
    for key, cells in cif.items():
        if key.startswith("_pdbx_unobs_or_zero_occ_atoms."):
            cells.append(cells[0])
    for field in ("auth_atom_id", "label_atom_id"):
        cif["_pdbx_unobs_or_zero_occ_atoms." + field][-1] = "C2"
    cif["_pdbx_unobs_or_zero_occ_atoms.occupancy_flag"][-1] = "1"
    path = stage(tmp_path, monkeypatch, entry, cif)
    with pytest.raises(ValueError, match="Reassess mixed protein occupancy or missing RNA atoms"):
        checker.run(path, apply=True)
    assert not (path / "assessment.json").exists()


def test_unexpected_mixed_protein(tmp_path, monkeypatch, entry, cif):
    # Give the previously unobserved CB coordinates at zero occupancy beside positive CA.
    row = next(i for i, pair in enumerate(zip(cif["_atom_site.label_asym_id"],
                                               cif["_atom_site.label_seq_id"], strict=True))
               if pair == ("P", "109"))
    for key, cells in cif.items():
        if key.startswith("_atom_site."):
            cells.append(cells[row])
    for field in ("auth_atom_id", "label_atom_id"):
        cif["_atom_site." + field][-1] = "CB"
    cif["_atom_site.occupancy"][-1] = "0"
    cif["_pdbx_unobs_or_zero_occ_atoms.occupancy_flag"][-1] = "0"
    path = stage(tmp_path, monkeypatch, entry, cif)
    with pytest.raises(ValueError, match="Reassess mixed protein occupancy or missing RNA atoms"):
        checker.run(path, apply=True)
    assert not (path / "assessment.json").exists()


def test_guard_private_paths(workspace):
    source = workspace / checker.PDB
    source.chmod(0o644)
    with pytest.raises(ValueError, match="private regular"):
        checker.run(workspace, apply=True)
    source.chmod(0o600)
    output = workspace / "assessment.json"
    output.symlink_to(source)
    with pytest.raises(ValueError, match="private regular"):
        checker.run(workspace, apply=True)
    assert hashlib.sha256(source.read_bytes()).hexdigest() == checker.DIGESTS[checker.PDB]
