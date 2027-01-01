"""Check synthetic 1I6U-shaped inputs and private output for #427, 2027-01-01 UTC."""

import gzip
import hashlib
import io
import json
import xml.etree.ElementTree as ET

import pytest
from Bio.PDB import MMCIFIO

from scripts.adhoc import verify_s8_example as checker

RNA = "ACGU" * 9 + "A"
REFERENCE = "M" + "L" * 39 + "M" + "L" * 69 + "M" + "L" * 18 + "K"
DEPOSITED = "M" + "L" * 39 + "(MSE)" + "L" * 69 + "(MSE)" + "L" * 18 + "K"


@pytest.fixture
def entry(monkeypatch):
    monkeypatch.setattr(checker, "PROTEIN_SHA256", hashlib.sha256(REFERENCE.encode()).hexdigest())
    return {
        "primaryAccession": "P54041", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"taxonId": 243232}, "genes": [{"geneName": {"value": "rps8"}}],
        "proteinDescription": {
            "recommendedName": {"fullName": {"value": "Small ribosomal subunit protein uS8"}},
        },
        "features": [{"type": "Chain", "featureId": "PRO_0000126540", "location": {
            "start": {"modifier": "EXACT", "value": 1}, "end": {"modifier": "EXACT", "value": 130},
        }}],
        "entryAudit": {"entryVersion": 130, "sequenceVersion": 1}, "comments": [],
        "sequence": {"length": 130, "value": REFERENCE},
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1I6U", "properties": [
            {"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "2.60 A"},
            {"key": "Chains", "value": "A/B=1-130"},
        ]}],
        "references": [{"referencePositions": ["X-RAY CRYSTALLOGRAPHY"], "citation": {
            "title": checker.TITLE, "citationCrossReferences": [
                {"database": "PubMed", "id": checker.PMID}, {"database": "DOI", "id": checker.DOI},
            ],
        }}],
    }


@pytest.fixture
def article():
    return f"""<PubmedArticleSet><PubmedArticle>
    <MedlineCitation><PMID>{checker.PMID}</PMID><Article><ArticleTitle>{checker.TITLE}</ArticleTitle>
    <Abstract><AbstractText>Test crystal structure of ribosomal protein S8 bound to its target 16 S rRNA
    in Methanococcus jannaschii at 2.6 A resolution. Test the minor groove of helix H21.
    </AbstractText></Abstract></Article></MedlineCitation>
    <PubmedData><ArticleIdList><ArticleId IdType="doi">{checker.DOI}</ArticleId>
    <ArticleId IdType="pubmed">{checker.PMID}</ArticleId></ArticleIdList></PubmedData>
    </PubmedArticle></PubmedArticleSet>""".encode()


@pytest.fixture
def cif(monkeypatch):
    """Use invented polymers and one atom per modeled residue."""
    monkeypatch.setattr(checker, "RNA_SHA256", hashlib.sha256(RNA.encode()).hexdigest())
    monkeypatch.setattr(checker, "DEPOSITED_SHA256", hashlib.sha256(DEPOSITED.encode()).hexdigest())
    data = {}

    def add(category, fields, *values):
        for field, value in zip(fields.split(), values, strict=True):
            data.setdefault(f"_{category}.{field}", []).append(str(value))

    add("entry", "id", "1I6U")
    add("exptl", "method", "X-RAY DIFFRACTION")
    add("refine", "ls_d_res_high", "2.60")
    add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        "Structure model", 1, 3, "2024-10-09")
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
        "primary", checker.PMID, checker.DOI, checker.TITLE)
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
        "secondary", "?", "example", "A different study")
    for row in ("1 polymer syn", "2 polymer man", "3 non-polymer syn", "4 water nat"):
        add("entity", "id type src_method", *row.split())
    add("entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id pdbx_host_org_ncbi_taxonomy_id",
        2, 2190, 562)
    add("pdbx_entity_src_syn", "entity_id ncbi_taxonomy_id", 1, "?")
    add("chem_comp", "id type name", "MSE", "L-peptide linking", "SELENOMETHIONINE")
    for row in (("1", "UNP", "P54041", "2", "?", 1, REFERENCE), ("2", "PDB", "1I6U", "1", "?", "?", "?")):
        add("struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform pdbx_align_begin "
            "pdbx_seq_one_letter_code", *row)

    add("pdbx_struct_oper_list", "id type", 1, "identity operation")
    for i, group in enumerate(("A,C,E,I,K", "B,D,F,G,H,J,L"), 1):
        add("pdbx_struct_assembly", "id details oligomeric_count", i, "author_defined_assembly", 2)
        add("pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list", i, 1, group)
    fields = ("pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id label_seq_id auth_seq_id "
              "pdbx_PDB_ins_code label_comp_id auth_comp_id label_atom_id auth_atom_id occupancy "
              "group_PDB label_alt_id Cartn_x Cartn_y Cartn_z type_symbol")
    for entity, labels, mon, atom in ((3, "EFGH", "SO4", "S"), (4, "IJKL", "HOH", "O")):
        add("pdbx_entity_nonpoly", "entity_id comp_id", entity, mon)
        for label in labels:
            add("struct_asym", "id entity_id", label, entity)
            add("atom_site", fields, 1, entity, label, "A", ".", 200, "?", mon, mon, atom, atom,
                1, "HETATM", ".", 1, 2, 3, atom)
    flags = ("PDB_model_num polymer_flag occupancy_flag auth_asym_id auth_comp_id auth_seq_id "
             "PDB_ins_code label_asym_id label_comp_id label_seq_id")
    for entity, kind, labels, authors, sequence, atom, ref, accession in (
        (1, "polyribonucleotide", "AB", "CD", RNA, "P", 2, "1I6U"),
        (2, "polypeptide(L)", "CD", "AB", REFERENCE, "CA", 1, "P54041"),
    ):
        end = len(sequence)
        add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can pdbx_target_identifier nstd_monomer",
            entity, kind, ",".join(authors), DEPOSITED if entity == 2 else sequence, sequence, "?",
            "yes" if entity == 2 else "no")
        if entity == 1:
            names = list(RNA)
        else:
            names = ["MET"] + ["LEU"] * 39 + ["MSE"] + ["LEU"] * 69 + ["MSE"] + ["LEU"] * 18 + ["LYS"]
        for pos, mon in enumerate(names, 1):
            add("entity_poly_seq", "entity_id num mon_id", entity, pos, mon)
        for i, (label, author) in enumerate(zip(labels, authors, strict=True), 1):
            add("struct_asym", "id entity_id", label, entity)
            add("struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
                "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
                "pdbx_auth_seq_align_end", i if entity == 2 else i + 2, ref, "1I6U", author, 1, end,
                accession, 1, end, 1, end)
            add("struct_ref_seq", "pdbx_seq_align_beg_ins_code pdbx_seq_align_end_ins_code "
                "pdbx_db_align_beg_ins_code pdbx_db_align_end_ins_code", "?", "?", "?", "?")
            for pos, mon in enumerate(names, 1):
                missing = label == "C" and pos == 1 or label == "D" and pos <= 3
                auth = ("?", "?", "?") if missing else (pos, mon, mon)
                add("pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                    "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code",
                    label, entity, pos, mon, pos, *auth, author, ".")
                if missing:
                    add("pdbx_unobs_or_zero_occ_residues", flags, 1, "Y", 1, author, mon, pos,
                        "?", label, mon, pos)
                    continue
                if mon == "MSE":
                    add("struct_ref_seq_dif", "align_id pdbx_pdb_id_code mon_id pdbx_pdb_strand_id "
                        "seq_num pdbx_pdb_ins_code pdbx_seq_db_name pdbx_seq_db_accession_code "
                        "db_mon_id pdbx_seq_db_seq_num details pdbx_auth_seq_num",
                        i, "1I6U", mon, author, pos, "?", "UNP", accession, "MET", pos,
                        "modified residue", pos)
                    add("pdbx_struct_mod_residue", "label_asym_id label_comp_id label_seq_id auth_asym_id "
                        "auth_comp_id auth_seq_id PDB_ins_code parent_comp_id details",
                        label, mon, pos, author, mon, pos, "?", "MET", "SELENOMETHIONINE")
                    atom_id, group, symbol = "SE", "HETATM", "SE"
                else:
                    atom_id, group, symbol = atom, "ATOM", atom[0]
                add("atom_site", fields, 1, entity, label, author, pos, pos, "?", mon, mon,
                    atom_id, atom_id, 1, group, ".", 1, 2, -1, symbol)
    return data


@pytest.fixture
def workspace(tmp_path, monkeypatch, entry, article, cif):
    path = tmp_path.resolve() / "private"
    path.mkdir(mode=0o700)
    writer, stream = MMCIFIO(), io.StringIO()
    writer.set_dict({"data_": "1I6U", **cif})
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
    ref, rna = example["protein_reference"], example["rna"]
    assert protein["matched_residues"] == 128 and protein["canonical_matched_residues"] == 130
    assert protein["label_span"] == protein["author_span"] == protein["reference_span"] == [1, 130]
    assert protein["source_taxon"] == "NCBITaxon:2190" and protein["expression_host"] == "NCBITaxon:562"
    assert ref["taxon"] == "NCBITaxon:243232" and ref["chain_id"] == "PRO_0000126540"
    assert rna["taxon"] is rna["transcript"] is protein["assayed_isoform"] is None
    assert rna["reported_interaction"] == {"site": "H21 minor groove", "source": "PMID:11478863"}
    assert protein["differences"] == [
        {"label_position": i, "reference_position": i, "author_position": i, "reason": "modified residue",
         "deposited_monomer": "MSE", "reference_monomer": "MET"} for i in (41, 111)
    ]
    for role, field, sequence in (
        ("rna", "sequence_sha256", RNA), ("assayed_protein", "segment_sha256", DEPOSITED),
        ("assayed_protein", "canonical_segment_sha256", REFERENCE),
        ("protein_reference", "sequence_sha256", REFERENCE),
    ):
        assert example[role][field] == hashlib.sha256(sequence.encode()).hexdigest()
        assert sequence not in json.dumps(example)
    first, second = example["assemblies"]
    for assembly, labels, authors in ((first, "AC", "CA"), (second, "BD", "DB")):
        assert assembly["rna"]["any_positive_occupancy"] == [[1, 37]]
        for role, label, author in zip(("rna", "protein"), labels, authors, strict=True):
            assert assembly[role]["label_chain"] == label
            assert assembly[role]["author_chain"] == author
            assert assembly[role]["with_unobserved_atoms"] is None
    assert first["protein"]["missing"] == [[1, 1]]
    assert second["protein"]["missing"] == [[1, 3]]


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
    assert "assemblies" not in receipt and RNA not in receipt and REFERENCE not in receipt
    assert checker.run(workspace, apply=True) == json.loads(payload)
    assert output.stat().st_ino == metadata.st_ino and output.read_bytes() == payload
    output.write_bytes(b"prior")
    with pytest.raises(ValueError):
        checker.run(workspace, apply=True)
    assert output.read_bytes() == b"prior"


@pytest.mark.parametrize(("field", "index", "bad"), [
    ("entry.id", 0, "1RLG"), ("citation.pdbx_database_id_PubMed", 0, "0"),
    ("citation.title", 0, "Other"), ("citation.id", 1, "primary"),
    ("pdbx_audit_revision_history.minor_revision", 0, "2"),
    ("entity_src_gen.pdbx_host_org_ncbi_taxonomy_id", 0, "2190"),
    ("entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id", 0, "243232"),
    ("pdbx_entity_src_syn.ncbi_taxonomy_id", 0, "2190"),
    ("entity_poly.nstd_monomer", 1, "no"), ("chem_comp.type", 0, "non-polymer"),
    ("entity_poly_seq.mon_id", 77, "MET"), ("entity_poly_seq.mon_id", 0, "MSE"),
    ("struct_ref_seq.db_align_beg", -1, "2"), ("struct_ref_seq.pdbx_auth_seq_align_end", 0, "24"),
    ("struct_ref_seq.pdbx_db_align_end_ins_code", 1, "A"),
    ("struct_ref.pdbx_seq_one_letter_code", 0, "L" * 130),
    ("struct_ref_seq_dif.seq_num", 0, "111"), ("struct_ref_seq_dif.db_mon_id", 0, "SER"),
    ("struct_ref_seq_dif.details", 2, "engineered mutation"), ("struct_ref_seq_dif.align_id", 1, "2"),
    ("pdbx_struct_mod_residue.parent_comp_id", -1, "ALA"),
    ("pdbx_struct_mod_residue.label_seq_id", 0, "18"),
    ("pdbx_struct_mod_residue.auth_asym_id", -1, "A"),
    ("pdbx_poly_seq_scheme.auth_mon_id", 114, "MET"), ("pdbx_poly_seq_scheme.mon_id", 114, "MET"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,D,E,I,K"),
    ("pdbx_struct_assembly_gen.asym_id_list", 1, "B,D,F,G,H,I,L"),
    ("atom_site.auth_asym_id", -1, "A"), ("pdbx_unobs_or_zero_occ_residues.auth_seq_id", 0, "2"),
    ("atom_site.group_PDB", 8, "HETATM"), ("atom_site.type_symbol", 8, "Se"),
])
def test_inconsistent_deposit(cif, field, index, bad):
    cells = cif["_" + field]
    assert cells[index] != bad
    cells[index] = bad
    with pytest.raises(ValueError):
        rna, _ = checker.polymers(cif, REFERENCE)
        checker.crystal(cif, rna, REFERENCE)


@pytest.mark.parametrize("category", ["struct_ref_seq_dif", "pdbx_struct_mod_residue"])
@pytest.mark.parametrize("duplicate", [True, False])
def test_each_copy_needs_every_modified_site_once(cif, category, duplicate):
    for field, values in cif.items():
        if field.startswith("_" + category + "."):
            if duplicate:
                values[-1] = values[-2]
            else:
                values.pop()
    with pytest.raises(ValueError):
        rna, _ = checker.polymers(cif, REFERENCE)
        checker.crystal(cif, rna, REFERENCE)


@pytest.mark.parametrize("field,bad", [
    ("type_symbol", "S"), ("group_PDB", "ATOM"), ("occupancy", "0"), ("label_comp_id", "MET"),
    ("auth_comp_id", "MET"), ("label_asym_id", "C"),
])
def test_selenium_in_second_copy(cif, field, bad):
    index = max(i for i, mon in enumerate(cif["_atom_site.label_comp_id"]) if mon == "MSE")
    assert cif["_atom_site." + field][index] != bad
    cif["_atom_site." + field][index] = bad
    with pytest.raises(ValueError):
        checker.crystal(cif, RNA, REFERENCE)


@pytest.mark.parametrize("sites", [(0,), (131,), (True,), (41.0,), (41, 41), (40,)])
def test_invalid_selenomethionine_sites(cif, sites):
    with pytest.raises(ValueError, match="selenomethionine position"):
        checker.coverage(cif, RNA, REFERENCE, checker.LAYOUT, selenomethionines=sites)


@pytest.mark.parametrize(("entity", "suffix", "replacement"), [
    (0, "", RNA[:-1] + "U"), (0, "_can", "C" * 37),
    (1, "", REFERENCE), (1, "", DEPOSITED.replace("(MSE)", "M", 1)), (1, "_can", "L" + REFERENCE[1:]),
])
def test_wrong_polymer(cif, entity, suffix, replacement):
    cif["_entity_poly.pdbx_seq_one_letter_code" + suffix][entity] = replacement
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE)


@pytest.mark.parametrize("change", ["version", "chains", "citation", "study", "chain", "sequence", "name"])
def test_uniprot_reference(entry, change):
    assert checker.reference(entry) == REFERENCE
    if change == "version":
        entry["entryAudit"]["sequenceVersion"] = True
    elif change == "chains":
        entry["uniProtKBCrossReferences"][0]["properties"][2]["value"] = "A/B=7-130"
    elif change == "citation":
        entry["references"][0]["citation"]["citationCrossReferences"][0]["id"] = "0"
    elif change == "chain":
        entry["features"][0]["location"]["end"]["modifier"] = "UNKNOWN"
    elif change == "sequence":
        entry["sequence"]["value"] = "K" * 130
    elif change == "name":
        entry["proteinDescription"]["recommendedName"]["fullName"]["value"] = "other"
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


@pytest.mark.parametrize("phrase", [
    b"ribosomal protein S8", b"Methanococcus", b"minor groove of helix H21", b"crystal structure",
])
def test_primary_experiment(article, phrase):
    title, abstract = article.split(b"<AbstractText>")
    assert abstract.count(phrase) == 1
    with pytest.raises(ValueError, match="H21 interaction"):
        checker.check_article(title + b"<AbstractText>" + abstract.replace(phrase, b"unknown"))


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
