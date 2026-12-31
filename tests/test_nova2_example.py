"""Check synthetic 1EC6-shaped inputs and private output for #362, 2026-12-31 UTC."""

import gzip
import hashlib
import io
import json
import xml.etree.ElementTree as ET

import pytest
from Bio.PDB import MMCIFIO

from scripts.adhoc import verify_nova2_example as checker

RNA = "U" * 20
SEGMENT = "K" + "L" * 84 + "Q"
DEPOSITED = "M" + SEGMENT
REFERENCE = "L" * 376 + "G" + "L" * 27 + "A" + SEGMENT + "G"


@pytest.fixture
def entry():
    return {
        "primaryAccession": "Q9UNW9", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"taxonId": 9606}, "genes": [{"geneName": {"value": "NOVA2"}}],
        "entryAudit": {"entryVersion": 174, "sequenceVersion": 1}, "comments": [],
        "sequence": {"length": 492, "value": REFERENCE},
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1EC6", "properties": [
            {"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "2.40 A"},
            {"key": "Chains", "value": "A/B=406-491"},
        ]}],
        "references": [{"referencePositions": ["X-RAY CRYSTALLOGRAPHY IN COMPLEX WITH RNA"], "citation": {
            "title": checker.TITLE, "citationCrossReferences": [
                {"database": "PubMed", "id": checker.PMID}, {"database": "DOI", "id": checker.DOI},
            ],
        }}],
    }


@pytest.fixture
def article():
    return f"""<PubmedArticleSet><PubmedArticle>
    <MedlineCitation><PMID>{checker.PMID}</PMID><Article><ArticleTitle>{checker.TITLE}</ArticleTitle>
    <Abstract><AbstractText>Test KH3 of Nova-2 bound to a stem loop RNA at 2.4 A resolution.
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

    add("entry", "id", "1EC6")
    add("exptl", "method", "X-RAY DIFFRACTION")
    add("refine", "ls_d_res_high", "2.40")
    add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        "Structure model", 1, 4, "2024-02-07")
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
        "primary", checker.PMID, checker.DOI.upper(), checker.TITLE)
    for row in ("1 polymer syn", "2 polymer man", "3 water nat"):
        add("entity", "id type src_method", *row.split())
    add("entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", 2, 9606)
    for row in ("1 UNP Q9UNW9 2 ?", "2 PDB 1EC6 1 ?"):
        add("struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform", *row.split())

    add("pdbx_struct_oper_list", "id type", 1, "identity operation")
    for i, group in enumerate(("B,C,F,G", "A,D,E,H"), 1):
        add("pdbx_struct_assembly", "id details oligomeric_count", i, "author_defined_assembly", 2)
        add("pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list", i, 1, group)
    fields = ("pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id label_seq_id auth_seq_id "
              "pdbx_PDB_ins_code label_comp_id auth_comp_id label_atom_id auth_atom_id occupancy "
              "group_PDB label_alt_id Cartn_x Cartn_y Cartn_z")
    add("pdbx_entity_nonpoly", "entity_id comp_id", 3, "HOH")
    for label in "EFGH":
        add("struct_asym", "id entity_id", label, 3)
        add("atom_site", fields, 1, 3, label, "A", ".", 200, "?", "HOH", "HOH", "O", "O", 1,
            "HETATM", ".", 1, 2, 3)

    flags = ("PDB_model_num polymer_flag occupancy_flag auth_asym_id auth_comp_id auth_seq_id "
             "PDB_ins_code label_asym_id label_comp_id label_seq_id")
    for entity, kind, labels, authors, sequence, atom, ref, accession in (
        (1, "polyribonucleotide", "AB", "CD", RNA, "P", 2, "1EC6"),
        (2, "polypeptide(L)", "CD", "AB", DEPOSITED, "CA", 1, "Q9UNW9"),
    ):
        offset = 3 if entity == 2 else 0
        end = len(sequence)
        add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can pdbx_target_identifier",
            entity, kind, ",".join(authors), sequence, sequence, "?")
        names = [{"M": "MET", "L": "LEU", "K": "LYS", "Q": "GLN", "U": "U"}[aa] for aa in sequence]
        for pos, mon in enumerate(names, 1):
            add("entity_poly_seq", "entity_id num mon_id", entity, pos, mon)
        for i, (label, author) in enumerate(zip(labels, authors, strict=True), 1):
            add("struct_asym", "id entity_id", label, entity)
            add("struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
                "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
                "pdbx_auth_seq_align_end", i if offset else i + 2, ref, "1EC6", author, 1, end, accession,
                406 if offset else 1, 491 if offset else end, 1 + offset, end + offset)
            if entity == 2:
                add("struct_ref_seq_dif", "align_id pdbx_pdb_id_code mon_id pdbx_pdb_strand_id "
                    "seq_num pdbx_pdb_ins_code pdbx_seq_db_name pdbx_seq_db_accession_code "
                    "db_mon_id pdbx_seq_db_seq_num details pdbx_auth_seq_num", i, "1EC6", "MET",
                    author, 1, "?", "UNP", accession, "ALA", 377, "cloning artifact", 4)
            for pos, mon in enumerate(names, 1):
                number = pos + offset
                missing = label == "D" and pos >= 85
                auth = ("?", "?", "?") if missing else (number, mon, mon)
                add("pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                    "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code",
                    label, entity, pos, mon, number, *auth, author, ".")
                residue = (author, mon, number, "?", label, mon, pos)
                if missing:
                    add("pdbx_unobs_or_zero_occ_residues", flags, 1, "Y", 1, *residue)
                    continue
                if label == "D" and pos in (1, 2, 3, 83):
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
    writer.set_dict({"data_": "1EC6", **cif})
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
    assert protein["matched_residues"] == 86
    assert protein["label_span"] == [2, 87] and protein["author_span"] == [5, 90]
    assert protein["reference_span"] == [406, 491]
    excluded = protein["excluded_residue"]
    assert excluded["label_position"] == 1 and excluded["author_position"] == 4
    assert excluded["reason"] == "cloning artifact"
    assert excluded["reported_reference_position"] == 377
    assert excluded["reported_reference_monomer"] == "ALA"
    assert excluded["reference_status"] == "unresolved" and excluded["reference_position"] is None
    assert protein["assayed_isoform"] is example["protein_reference"]["displayed"] is None
    assert example["rna"]["transcript"] is example["rna"]["taxon"] is None
    for role, field, sequence in (
        ("rna", "sequence_sha256", RNA), ("assayed_protein", "segment_sha256", SEGMENT),
        ("assayed_protein", "deposited_sha256", DEPOSITED),
        ("protein_reference", "sequence_sha256", REFERENCE),
    ):
        assert example[role][field] == hashlib.sha256(sequence.encode()).hexdigest()
        assert sequence not in json.dumps(example)
    first, second = example["assemblies"]
    for assembly, labels, authors in ((first, "BC", "DA"), (second, "AD", "CB")):
        assert assembly["rna"]["with_coordinates"] == [[1, 20]]
        for role, label, author in zip(("rna", "protein"), labels, authors, strict=True):
            assert assembly[role]["label_chain"] == label
            assert assembly[role]["author_chain"] == author
    assert first["protein"]["with_coordinates"] == [[1, 87]]
    assert second["protein"]["with_coordinates"] == [[1, 84]]
    assert second["protein"]["missing"] == [[85, 87]]
    assert second["protein"]["with_unobserved_atoms"] == [[1, 3], [83, 83]]


def test_private_save_once(workspace, monkeypatch, capsys):
    monkeypatch.setattr(checker, "DIRECTORY", workspace)
    output = workspace / "assessment.json"
    checker.main([])
    receipt = capsys.readouterr().out
    assert not output.exists()
    checker.main(["--apply"])
    assert capsys.readouterr().out == receipt
    payload, metadata = output.read_bytes(), output.stat()
    assert metadata.st_mode & 0o777 == 0o600 and hashlib.sha256(payload).hexdigest() in receipt
    assert "assemblies" not in receipt and RNA not in receipt and SEGMENT not in receipt
    assert checker.run(workspace, apply=True) == json.loads(payload)
    assert output.stat().st_ino == metadata.st_ino and output.read_bytes() == payload
    output.write_bytes(b"prior")
    with pytest.raises(ValueError):
        checker.run(workspace, apply=True)
    assert output.read_bytes() == b"prior"


@pytest.mark.parametrize(("field", "bad"), [
    ("entry.id", "1URN"), ("citation.pdbx_database_id_PubMed", "0"),
    ("pdbx_audit_revision_history.minor_revision", "3"), ("entity_poly_seq.mon_id", "LEU"),
    ("struct_ref_seq.db_align_beg", "405"), ("struct_ref_seq.pdbx_auth_seq_align_beg", "5"),
    ("struct_ref_seq.seq_align_beg", "2"), ("struct_ref_seq_dif.align_id", "1"),
    ("struct_ref_seq_dif.mon_id", "ALA"), ("struct_ref_seq_dif.db_mon_id", "GLY"),
    ("struct_ref_seq_dif.seq_num", "2"), ("struct_ref_seq_dif.pdbx_seq_db_seq_num", "405"),
    ("struct_ref_seq_dif.pdbx_auth_seq_num", "5"), ("struct_ref_seq_dif.details", "conflict"),
    ("pdbx_poly_seq_scheme.pdb_seq_num", "87"), ("pdbx_struct_assembly_gen.asym_id_list", "B,D,E,H"),
    ("pdbx_struct_assembly_gen.asym_id_list", "A,D,F,G"), ("atom_site.auth_seq_id", "84"),
    ("atom_site.auth_asym_id", "A"), ("pdbx_unobs_or_zero_occ_atoms.auth_seq_id", "83"),
    ("pdbx_unobs_or_zero_occ_residues.auth_seq_id", "87"),
])
def test_inconsistent_deposit(cif, field, bad):
    cells = cif["_" + field]
    assert cells[-1] != bad
    cells[-1] = bad
    with pytest.raises(ValueError):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE))


@pytest.mark.parametrize(("entity", "replacement"), [
    (0, RNA[:-1] + "C"), (1, "A" + SEGMENT), (1, "M" + SEGMENT[1:] + "Q"), (1, DEPOSITED[:-1] + "K"),
])
def test_wrong_polymer(cif, entity, replacement):
    for suffix in ("", "_can"):
        cif["_entity_poly.pdbx_seq_one_letter_code" + suffix][entity] = replacement
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE)


def test_reassess_if_the_reported_out_of_range_monomer_changes(cif):
    changed = REFERENCE[:376] + "A" + REFERENCE[377:]
    assert changed[405:491] == SEGMENT
    with pytest.raises(ValueError, match="cloning artifact"):
        checker.polymers(cif, changed)


@pytest.mark.parametrize("position", [406, 491])
def test_both_ends_of_reference_including_missing_residues(cif, position):
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE[:position - 1] + "R" + REFERENCE[position:])


@pytest.mark.parametrize("change", ["version", "chains", "citation", "study"])
def test_uniprot_reference(entry, change):
    assert checker.reference(entry) == REFERENCE
    if change == "version":
        entry["entryAudit"]["sequenceVersion"] = 2
    elif change == "chains":
        entry["uniProtKBCrossReferences"][0]["properties"][2]["value"] = "A/B=405-491"
    elif change == "citation":
        entry["references"][0]["citation"]["citationCrossReferences"][0]["id"] = "0"
    else:
        entry["references"][0]["referencePositions"] = ["PREFERENCE"]
    with pytest.raises(ValueError):
        checker.reference(entry)


@pytest.mark.parametrize("path", [
    "MedlineCitation/PMID", "MedlineCitation/Article/ArticleTitle",
    "PubmedData/ArticleIdList/ArticleId[@IdType='pubmed']",
    "PubmedData/ArticleIdList/ArticleId[@IdType='doi']",
])
def test_primary_identifiers(article, path):
    checker.check_article(article)
    root = ET.fromstring(article)
    root.find("PubmedArticle/" + path).text = "unknown"
    with pytest.raises(ValueError):
        checker.check_article(ET.tostring(root))


@pytest.mark.parametrize("phrase", [b"KH3", b"Nova-2", b"stem loop RNA", b"2.4 A resolution"])
def test_primary_experiment(article, phrase):
    assert article.count(phrase) == 1
    with pytest.raises(ValueError):
        checker.check_article(article.replace(phrase, b"unknown"))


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
