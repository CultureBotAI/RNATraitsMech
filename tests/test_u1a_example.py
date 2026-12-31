"""Check synthetic 1URN-shaped inputs and private output for #359, 2026-12-31 UTC."""

import gzip
import hashlib
import io
import json
import xml.etree.ElementTree as ET

import pytest
from Bio.PDB import MMCIFIO

from scripts.adhoc import verify_u1a_example as checker

RNA = "U" * 21
REFERENCE = "M" * 30 + "Y" + "M" * 4 + "Q" + "M" * 246
SEGMENT = "M" * 29 + "H" + "M" * 4 + "R" + "M" * 62


@pytest.fixture
def entry():
    return {
        "primaryAccession": "P09012", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"taxonId": 9606}, "genes": [{"geneName": {"value": "SNRPA"}}],
        "entryAudit": {"entryVersion": 261, "sequenceVersion": 3}, "comments": [],
        "sequence": {"length": 282, "value": REFERENCE},
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1URN", "properties": [
            {"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "1.92 A"},
            {"key": "Chains", "value": "A/B/C=2-98"},
        ]}],
        "references": [{"referencePositions": ["X-RAY CRYSTALLOGRAPHY"], "citation": {
            "title": checker.TITLE.replace("1.92 A", "1.92-A"), "citationCrossReferences": [
                {"database": "PubMed", "id": checker.PMID}, {"database": "DOI", "id": checker.DOI},
            ],
        }}],
    }


@pytest.fixture
def article():
    return f"""<PubmedArticleSet><PubmedArticle>
    <MedlineCitation><PMID>{checker.PMID}</PMID><Article><ArticleTitle>{checker.TITLE}</ArticleTitle>
    <Abstract><AbstractText>Test U1A bound to a 21-nucleotide RNA hairpin at 1.92 A resolution.
    </AbstractText></Abstract></Article></MedlineCitation>
    <PubmedData><ArticleIdList><ArticleId IdType="doi">{checker.DOI}</ArticleId>
    <ArticleId IdType="pubmed">{checker.PMID}</ArticleId></ArticleIdList></PubmedData>
    </PubmedArticle></PubmedArticleSet>""".encode()


@pytest.fixture
def cif(monkeypatch):
    """Use invented polymers and one atom per modeled residue."""
    monkeypatch.setattr(checker, "RNA_SHA256", hashlib.sha256(RNA.encode()).hexdigest())
    data = {}

    def add(category, fields, *values):
        for field, value in zip(fields.split(), values, strict=True):
            data.setdefault(f"_{category}.{field}", []).append(str(value))

    add("entry", "id", "1URN")
    add("exptl", "method", "X-RAY DIFFRACTION")
    add("refine", "ls_d_res_high", "1.920")
    add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        "Structure model", 1, 4, "2024-02-14")
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
        "primary", checker.PMID, checker.DOI, checker.TITLE)
    for row in ("1 polymer syn", "2 polymer man", "3 non-polymer syn", "4 non-polymer syn", "5 water nat"):
        add("entity", "id type src_method", *row.split())
    add("entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", 2, 9606)
    for row in ("1 UNP P09012 2 ?", "2 PDB 1URN 1 ?"):
        add("struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform", *row.split())

    add("pdbx_struct_oper_list", "id type", 1, "identity operation")
    for i, group in enumerate(("A,D,L,O", "B,E,G,H,I,M,P", "C,F,J,K,N,Q"), 1):
        add("pdbx_struct_assembly", "id details oligomeric_count", i, "author_defined_assembly", 2)
        add("pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list", i, 1, group)
    fields = ("pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id label_seq_id auth_seq_id "
              "pdbx_PDB_ins_code label_comp_id auth_comp_id label_atom_id auth_atom_id occupancy "
              "group_PDB label_alt_id Cartn_x Cartn_y Cartn_z")
    for entity, mon, labels in ((3, "CL", "G"), (4, "GOL", "HIJK"), (5, "HOH", "LMNOPQ")):
        add("pdbx_entity_nonpoly", "entity_id comp_id", entity, mon)
        atom = "CL" if mon == "CL" else "O"
        for label in labels:
            add("struct_asym", "id entity_id", label, entity)
            add("atom_site", fields, 1, entity, label, "A", ".", 200, "?", mon, mon, atom, atom, 1,
                "HETATM", ".", 1, 2, 3)

    flags = ("PDB_model_num polymer_flag occupancy_flag auth_asym_id auth_comp_id auth_seq_id "
             "PDB_ins_code label_asym_id label_comp_id label_seq_id")
    for entity, kind, labels, authors, sequence, atom, ref, accession in (
        (1, "polyribonucleotide", "ABC", "PQR", RNA, "P", 2, "1URN"),
        (2, "polypeptide(L)", "DEF", "ABC", SEGMENT, "CA", 1, "P09012"),
    ):
        offset = 1 if entity == 2 else 0
        end = len(sequence)
        add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can pdbx_target_identifier",
            entity, kind, ",".join(authors), sequence, sequence, "?")
        names = [{"M": "MET", "H": "HIS", "R": "ARG", "U": "U"}[letter] for letter in sequence]
        for pos, mon in enumerate(names, 1):
            add("entity_poly_seq", "entity_id num mon_id", entity, pos, mon)
        for i, (label, author) in enumerate(zip(labels, authors, strict=True), 1):
            add("struct_asym", "id entity_id", label, entity)
            add("struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
                "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
                "pdbx_auth_seq_align_end", i if offset else i + 3, ref, "1URN", author, 1, end, accession,
                1 + offset, end + offset, 1 + offset, end + offset)
            if entity == 2:
                for pos, mon, original in ((30, "HIS", "TYR"), (35, "ARG", "GLN")):
                    add("struct_ref_seq_dif", "align_id pdbx_pdb_id_code mon_id pdbx_pdb_strand_id "
                        "seq_num pdbx_pdb_ins_code pdbx_seq_db_name pdbx_seq_db_accession_code "
                        "db_mon_id pdbx_seq_db_seq_num details pdbx_auth_seq_num", i, "1URN", mon,
                        author, pos, "?", "UNP", accession, original, pos + 1, "engineered mutation", pos + 1)
            for pos, mon in enumerate(names, 1):
                number = pos + offset
                missing = (label in "AC" and pos == 14) or (entity == 2 and pos == 97)
                auth = ("?", "?", "?") if missing else (number, mon, mon)
                add("pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                    "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code",
                    label, entity, pos, mon, number, *auth, author, ".")
                residue = (author, mon, number, "?", label, mon, pos)
                if missing:
                    add("pdbx_unobs_or_zero_occ_residues", flags, 1, "Y", 1, *residue)
                    continue
                if label == "D" and pos == 6:
                    add("pdbx_unobs_or_zero_occ_atoms", flags + " auth_atom_id label_atom_id",
                        1, "Y", 1, *residue, "CB", "CB")
                add("atom_site", fields, 1, entity, label, author, pos, number, "?", mon, mon,
                    atom, atom, 1, "ATOM", ".", 1, 2, -1)
    return data


@pytest.fixture
def workspace(tmp_path, monkeypatch, entry, article, cif):
    path = tmp_path.resolve() / "private"
    path.mkdir(mode=0o700)
    writer, stream = MMCIFIO(), io.StringIO()
    writer.set_dict({"data_": "1URN", **cif})
    writer.save(stream)
    body = json.dumps(entry).encode()
    release = b"x-uniprot-release: test_release\r\n"
    header = b"HTTP/2 200\r\n" + release + b"\r\n"
    inputs = {checker.PDB: gzip.compress(stream.getvalue().encode()), checker.UNIPROT: body,
              checker.ARTICLE: article, checker.HEADER: header}
    for name, data in inputs.items():
        (path / name).write_bytes(data)
        (path / name).chmod(0o600)
        if name in checker.DIGESTS:
            monkeypatch.setitem(checker.DIGESTS, name, hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(checker, "HEADER_SHA256", hashlib.sha256(header).hexdigest())
    monkeypatch.setattr(checker, "RELEASE_AND_BODY", hashlib.sha256(release + body).hexdigest())
    return path


def test_observation(workspace):
    preview = checker.run(workspace)
    output = workspace / "assessment.json"
    assert not output.exists()
    example = preview["example"]
    protein = example["assayed_protein"]
    assert protein["matched_residues"] == 95 and len(protein["differences"]) == 2
    assert protein["reference_span"] == [2, 98] and protein["label_span"] == [1, 97]
    assert protein["assayed_isoform"] is example["protein_reference"]["displayed"] is None
    assert example["rna"]["transcript"] is example["rna"]["taxon"] is None
    for role, field, sequence in (
        ("rna", "sequence_sha256", RNA), ("assayed_protein", "segment_sha256", SEGMENT),
        ("protein_reference", "sequence_sha256", REFERENCE),
    ):
        assert example[role][field] == hashlib.sha256(sequence.encode()).hexdigest()
        assert sequence not in json.dumps(example)
    first, second, third = example["assemblies"]
    assert first["rna"]["with_coordinates"] == third["rna"]["with_coordinates"] == [[1, 13], [15, 21]]
    assert second["rna"]["with_coordinates"] == [[1, 21]]
    assert first["protein"]["with_unobserved_atoms"] == [[6, 6]]
    assert third["protein"]["missing"] == [[97, 97]]
    assert checker.run(workspace, apply=True) == preview
    inode = output.stat().st_ino
    assert checker.run(workspace, apply=True) == preview
    assert output.stat().st_ino == inode and json.loads(output.read_bytes()) == preview
    output.write_bytes(b"prior")
    with pytest.raises(ValueError):
        checker.run(workspace, apply=True)
    assert output.read_bytes() == b"prior"


@pytest.mark.parametrize(("field", "value"), [
    ("entry.id", "1CVJ"), ("citation.pdbx_database_id_PubMed", "0"),
    ("pdbx_audit_revision_history.minor_revision", "3"), ("entity_poly_seq.mon_id", "HIS"),
    ("struct_ref_seq.db_align_beg", "1"), ("struct_ref_seq.pdbx_auth_seq_align_end", "97"),
    ("struct_ref_seq_dif.align_id", "2"), ("struct_ref_seq_dif.db_mon_id", "ARG"),
    ("struct_ref_seq_dif.seq_num", "36"), ("struct_ref_seq_dif.pdbx_seq_db_seq_num", "35"),
    ("struct_ref_seq_dif.pdbx_auth_seq_num", "35"), ("struct_ref_seq_dif.details", "conflict"),
    ("pdbx_poly_seq_scheme.pdb_seq_num", "97"), ("pdbx_struct_assembly_gen.asym_id_list", "C,E,J,K,N,Q"),
    ("pdbx_struct_assembly_gen.asym_id_list", "C,F,J,K,N,P"), ("atom_site.auth_seq_id", "96"),
    ("atom_site.auth_asym_id", "F"), ("atom_site.Cartn_z", "nan"), ("atom_site.occupancy", "0"),
    ("pdbx_unobs_or_zero_occ_atoms.auth_seq_id", "6"), ("pdbx_unobs_or_zero_occ_residues.auth_seq_id", "97"),
])
def test_inconsistent_deposit(cif, field, value):
    cells = cif["_" + field]
    assert cells[-1] != value
    cells[-1] = value
    with pytest.raises(ValueError):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE))


@pytest.mark.parametrize(("entity", "replacement"), [
    (0, RNA[:-1] + "C"), (1, REFERENCE[1:98]), (1, SEGMENT[:-1] + "G"),
])
def test_sequence_and_reported_differences_must_agree(cif, entity, replacement):
    for suffix in ("", "_can"):
        cif["_entity_poly.pdbx_seq_one_letter_code" + suffix][entity] = replacement
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE)


def test_wrong_reference_residue(cif):
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE.replace("Y", "F"))


def test_wrong_version_or_preference_only(entry):
    assert checker.reference(entry) == REFERENCE
    entry["entryAudit"]["sequenceVersion"] = 2
    with pytest.raises(ValueError):
        checker.reference(entry)
    entry["entryAudit"]["sequenceVersion"] = 3
    entry["references"][0]["referencePositions"] = ["PREFERENCE"]
    with pytest.raises(ValueError):
        checker.reference(entry)


@pytest.mark.parametrize(("path", "message"), [
    ("MedlineCitation/PMID", "primary PMID"),
    ("PubmedData/ArticleIdList/ArticleId[@IdType='pubmed']", "article identifiers"),
    ("PubmedData/ArticleIdList/ArticleId[@IdType='doi']", "article identifiers"),
    ("MedlineCitation/Article/ArticleTitle", "article title"),
])
def test_primary_identifiers_and_title(article, path, message):
    checker.check_article(article)
    root = ET.fromstring(article)
    root.find("PubmedArticle/" + path).text = "unknown"
    with pytest.raises(ValueError, match=message):
        checker.check_article(ET.tostring(root))


@pytest.mark.parametrize("phrase", ["21-nucleotide", "1.92 A resolution"])
def test_experimental_pair_in_abstract(article, phrase):
    root = ET.fromstring(article)
    node = root.find("PubmedArticle/MedlineCitation/Article/Abstract/AbstractText")
    node.text = node.text.replace(phrase, "unknown")
    with pytest.raises(ValueError, match="experimental pair"):
        checker.check_article(ET.tostring(root))


@pytest.mark.parametrize("name", [*checker.DIGESTS, checker.HEADER])
def test_swapped_sources(workspace, name):
    other = checker.ARTICLE if name == checker.UNIPROT else checker.UNIPROT
    (workspace / name).write_bytes((workspace / other).read_bytes())
    with pytest.raises(ValueError):
        checker.run(workspace, apply=True)
    assert not (workspace / "assessment.json").exists()


def test_release_bound_to_body(workspace, monkeypatch):
    path = workspace / checker.HEADER
    changed = path.read_bytes().replace(b"test_release", b"wrong_release")
    path.write_bytes(changed)
    monkeypatch.setattr(checker, "HEADER_SHA256", hashlib.sha256(changed).hexdigest())
    with pytest.raises(ValueError):
        checker.run(workspace, apply=True)
    assert not (workspace / "assessment.json").exists()


def test_private_receipt(workspace, monkeypatch, capsys):
    monkeypatch.setattr(checker, "DIRECTORY", workspace)
    checker.main([])
    receipt = capsys.readouterr().out
    with pytest.raises(SystemExit):
        checker.main(["--app"])
    output = workspace / "assessment.json"
    assert not output.exists()
    checker.main(["--apply"])
    assert receipt == capsys.readouterr().out
    assert hashlib.sha256(output.read_bytes()).hexdigest() in receipt
    assert RNA not in receipt and SEGMENT not in receipt and "assemblies" not in receipt


@pytest.mark.parametrize(("field", "value"), [
    ("label_alt_id", "A"), ("Cartn_x", "inf"), ("Cartn_z", "nan"),
    ("occupancy", "nan"), ("occupancy", "-0.1"), ("occupancy", "1.1"),
])
def test_nonpolymer_atom_checks(cif, field, value):
    i = cif["_atom_site.group_PDB"].index("HETATM")
    cif["_atom_site." + field][i] = value
    with pytest.raises(ValueError, match="alternate sites, coordinates or occupancy"):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE))
