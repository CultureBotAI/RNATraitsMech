"""Check synthetic 1RLG-shaped inputs and private output for #421, 2027-01-01 UTC."""

import gzip
import hashlib
import io
import json
import xml.etree.ElementTree as ET

import pytest
from Bio.PDB import MMCIFIO

from scripts.adhoc import verify_l7ae_example as checker

RNA = "ACUGU" + "C" * 12 + "UAAU" + "G" * 4
ANNOTATED = "AC(5BU)G(5BU)" + "C" * 12 + "UAA(5BU)" + "G" * 4
REFERENCE = "M" + "L" * 117 + "K"


@pytest.fixture
def entry(monkeypatch):
    monkeypatch.setattr(checker, "PROTEIN_SHA256", hashlib.sha256(REFERENCE.encode()).hexdigest())
    return {
        "primaryAccession": "O29494", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"taxonId": 224325}, "genes": [{"geneName": {"value": "rpl7ae"}}],
        "proteinDescription": {
            "recommendedName": {"fullName": {"value": "Large ribosomal subunit protein eL8"}},
            "alternativeNames": [{"fullName": {"value": "50S ribosomal protein L7Ae"}}],
        },
        "features": [{"type": "Chain", "featureId": "PRO_0000136789", "location": {
            "start": {"modifier": "EXACT", "value": 1}, "end": {"modifier": "EXACT", "value": 119},
        }}],
        "entryAudit": {"entryVersion": 145, "sequenceVersion": 1}, "comments": [],
        "sequence": {"length": 119, "value": REFERENCE},
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1RLG", "properties": [
            {"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "2.70 A"},
            {"key": "Chains", "value": "A/B=1-119"},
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
    <Abstract><AbstractText>Test crystal structure from Archaeoglobus fulgidus with
    L7Ae protein and a box C/D RNA. A box C/D RNA forms a classical kink-turn in this fixture.
    </AbstractText></Abstract></Article></MedlineCitation>
    <PubmedData><ArticleIdList><ArticleId IdType="doi">{checker.DOI}</ArticleId>
    <ArticleId IdType="pubmed">{checker.PMID}</ArticleId></ArticleIdList></PubmedData>
    </PubmedArticle></PubmedArticleSet>""".encode()


@pytest.fixture
def cif(monkeypatch):
    """Use invented polymers and one atom per modeled residue."""
    monkeypatch.setattr(checker, "CANONICAL_SHA256", hashlib.sha256(RNA.encode()).hexdigest())
    monkeypatch.setattr(checker, "ANNOTATED_SHA256", hashlib.sha256(ANNOTATED.encode()).hexdigest())
    data = {}

    def add(category, fields, *values):
        for field, value in zip(fields.split(), values, strict=True):
            data.setdefault(f"_{category}.{field}", []).append(str(value))

    add("entry", "id", "1RLG")
    add("exptl", "method", "X-RAY DIFFRACTION")
    add("refine", "ls_d_res_high", "2.7")
    add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        "Structure model", 1, 4, "2024-02-14")
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
        "primary", checker.PMID, checker.DOI, checker.TITLE)
    for row in ("1 polymer syn", "2 polymer man"):
        add("entity", "id type src_method", *row.split())
    add("entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id pdbx_host_org_ncbi_taxonomy_id",
        2, 2234, 511693)
    add("chem_comp", "id type", "5BU", "RNA linking")
    for row in (("1", "UNP", "O29494", "2", "?", 1, REFERENCE), ("2", "PDB", "1RLG", "1", "?", "?", "?")):
        add("struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform pdbx_align_begin "
            "pdbx_seq_one_letter_code", *row)

    add("pdbx_struct_oper_list", "id type", 1, "identity operation")
    for i, group in enumerate(("A,C", "B,D"), 1):
        add("pdbx_struct_assembly", "id details oligomeric_count", i, "author_defined_assembly", 2)
        add("pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list", i, 1, group)
    fields = ("pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id label_seq_id auth_seq_id "
              "pdbx_PDB_ins_code label_comp_id auth_comp_id label_atom_id auth_atom_id occupancy "
              "group_PDB label_alt_id Cartn_x Cartn_y Cartn_z type_symbol")
    flags = ("PDB_model_num polymer_flag occupancy_flag auth_asym_id auth_comp_id auth_seq_id "
             "PDB_ins_code label_asym_id label_comp_id label_seq_id")
    for entity, kind, labels, authors, sequence, atom, ref, accession in (
        (1, "polyribonucleotide", "AB", "CD", RNA, "P", 2, "1RLG"),
        (2, "polypeptide(L)", "CD", "AB", REFERENCE, "CA", 1, "O29494"),
    ):
        end = len(sequence)
        add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can pdbx_target_identifier nstd_monomer",
            entity, kind, ",".join(authors), ANNOTATED if entity == 1 else sequence, sequence, "?",
            "yes" if entity == 1 else "no")
        if entity == 1:
            names = ["5BU" if i in (3, 5, 21) else base for i, base in enumerate(sequence, 1)]
        else:
            names = ["MET"] + ["LEU"] * 117 + ["LYS"]
        for pos, mon in enumerate(names, 1):
            add("entity_poly_seq", "entity_id num mon_id", entity, pos, mon)
        for i, (label, author) in enumerate(zip(labels, authors, strict=True), 1):
            add("struct_asym", "id entity_id", label, entity)
            add("struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
                "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
                "pdbx_auth_seq_align_end", i if entity == 2 else i + 2, ref, "1RLG", author, 1, end,
                accession, 1, end, 1, end)
            add("struct_ref_seq", "pdbx_seq_align_beg_ins_code pdbx_seq_align_end_ins_code "
                "pdbx_db_align_beg_ins_code pdbx_db_align_end_ins_code", "?", "?", "?", "?")
            for pos, mon in enumerate(names, 1):
                missing = label == "C" and pos <= 6 or label == "D" and pos in (1, 119)
                alias = {"A": "ADE", "C": "CYT", "U": "URI", "G": "GUA", "5BU": "URI"}.get(mon, mon)
                auth = ("?", "?", "?") if missing else (pos, mon, alias)
                add("pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                    "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code",
                    label, entity, pos, mon, pos, *auth, author, ".")
                if missing:
                    add("pdbx_unobs_or_zero_occ_residues", flags, 1, "Y", 1, author, mon, pos,
                        "?", label, mon, pos)
                    continue
                if mon == "5BU":
                    add("pdbx_struct_mod_residue", "label_asym_id label_comp_id label_seq_id auth_asym_id "
                        "auth_comp_id auth_seq_id PDB_ins_code parent_comp_id",
                        label, mon, pos, author, mon, pos, "?", "U")
                    atom_id, group, symbol = "BR", "HETATM", "BR"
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
    writer.set_dict({"data_": "1RLG", **cif})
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
    assert protein["matched_residues"] == 119
    assert protein["label_span"] == protein["author_span"] == protein["reference_span"] == [1, 119]
    assert protein["source_taxon"] == "NCBITaxon:2234" and protein["expression_host"] == "NCBITaxon:511693"
    assert example["protein_reference"]["taxon"] == "NCBITaxon:224325"
    rna = example["rna"]
    assert rna["taxon"] is rna["transcript"] is protein["assayed_isoform"] is None
    assert rna["reported_fold"] == {
        "name": "classical kink-turn", "scope": "bound", "source": "PMID:15130473",
    }
    assert rna["modified_residues"] == [
        {"label_position": i, "component": "5BU", "parent": "U"} for i in (3, 5, 21)
    ]
    for role, field, sequence in (
        ("rna", "sequence_sha256", ANNOTATED), ("rna", "canonical_sequence_sha256", RNA),
        ("assayed_protein", "segment_sha256", REFERENCE), ("protein_reference", "sequence_sha256", REFERENCE),
    ):
        assert example[role][field] == hashlib.sha256(sequence.encode()).hexdigest()
        assert sequence not in json.dumps(example)
    first, second = example["assemblies"]
    for assembly, labels, authors in ((first, "AC", "CA"), (second, "BD", "DB")):
        assert assembly["rna"]["any_positive_occupancy"] == [[1, 25]]
        for role, label, author in zip(("rna", "protein"), labels, authors, strict=True):
            assert assembly[role]["label_chain"] == label
            assert assembly[role]["author_chain"] == author
            assert assembly[role]["with_unobserved_atoms"] is None
    assert first["protein"]["missing"] == [[1, 6]]
    assert second["protein"]["missing"] == [[1, 1], [119, 119]]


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
    ("entry.id", 0, "1URN"), ("citation.pdbx_database_id_PubMed", 0, "0"),
    ("citation.title", 0, "Other"), ("pdbx_audit_revision_history.minor_revision", 0, "3"),
    ("entity_src_gen.pdbx_host_org_ncbi_taxonomy_id", 0, "2234"),
    ("entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id", 0, "224325"),
    ("entity_poly.nstd_monomer", 0, "no"), ("chem_comp.type", 0, "non-polymer"),
    ("entity_poly_seq.mon_id", 2, "U"), ("entity_poly_seq.mon_id", 17, "5BU"),
    ("struct_ref_seq.db_align_beg", -1, "2"), ("struct_ref_seq.pdbx_auth_seq_align_end", 0, "24"),
    ("struct_ref_seq.pdbx_db_align_end_ins_code", 1, "A"),
    ("struct_ref.pdbx_seq_one_letter_code", 0, "L" * 119),
    ("pdbx_struct_mod_residue.parent_comp_id", -1, "A"),
    ("pdbx_struct_mod_residue.label_seq_id", 0, "18"),
    ("pdbx_struct_mod_residue.auth_asym_id", -1, "C"),
    ("pdbx_poly_seq_scheme.auth_mon_id", 2, "5BU"), ("pdbx_poly_seq_scheme.mon_id", 2, "U"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,D"),
    ("pdbx_struct_assembly_gen.asym_id_list", 1, "B,D,E"),
    ("atom_site.auth_asym_id", -1, "A"), ("pdbx_unobs_or_zero_occ_residues.auth_seq_id", 0, "2"),
    ("atom_site.group_PDB", 2, "ATOM"), ("atom_site.group_PDB", 17, "HETATM"),
    ("atom_site.group_PDB", -1, "HETATM"), ("atom_site.label_comp_id", 27, "U"),
    ("atom_site.type_symbol", 2, "C"), ("atom_site.type_symbol", 17, "BR"),
    ("atom_site.type_symbol", 17, "Br"), ("atom_site.type_symbol", 17, "br"),
    ("atom_site.occupancy", 27, "0"), ("atom_site.occupancy", 0, "nan"),
])
def test_inconsistent_deposit(cif, field, index, bad):
    cells = cif["_" + field]
    assert cells[index] != bad
    cells[index] = bad
    with pytest.raises(ValueError):
        rna, _ = checker.polymers(cif, REFERENCE)
        checker.crystal(cif, rna, REFERENCE)


@pytest.mark.parametrize("field", [
    "_struct_ref_seq_dif.align_id", "_pdbx_entity_nonpoly.comp_id", "_pdbx_unobs_or_zero_occ_atoms.id",
])
def test_unexpected_annotations(cif, field):
    cif[field] = ["1"]
    with pytest.raises(ValueError):
        rna, _ = checker.polymers(cif, REFERENCE)
        checker.crystal(cif, rna, REFERENCE)


def test_missing_bromine_in_one_copy(cif):
    for field in ("label_atom_id", "auth_atom_id", "type_symbol"):
        cif["_atom_site." + field][27] = "P"
    with pytest.raises(ValueError, match="bromine"):
        checker.crystal(cif, RNA, REFERENCE)


@pytest.mark.parametrize(("entity", "suffix", "replacement"), [
    (0, "", RNA), (0, "", ANNOTATED.replace("(5BU)", "U", 1)), (0, "_can", RNA[:2] + "C" + RNA[3:]),
    (1, "", "L" + REFERENCE[1:]), (1, "_can", REFERENCE[:-1] + "L"),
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
        entry["uniProtKBCrossReferences"][0]["properties"][2]["value"] = "A/B=7-119"
    elif change == "citation":
        entry["references"][0]["citation"]["citationCrossReferences"][0]["id"] = "0"
    elif change == "chain":
        entry["features"][0]["location"]["end"]["modifier"] = "UNKNOWN"
    elif change == "sequence":
        entry["sequence"]["value"] = "K" * 119
    elif change == "name":
        entry["proteinDescription"]["alternativeNames"] = []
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
    b"L7Ae protein", b"Archaeoglobus", b"classical kink-turn", b"crystal structure",
])
def test_primary_experiment(article, phrase):
    title, abstract = article.split(b"<AbstractText>")
    assert abstract.count(phrase) == 1
    with pytest.raises(ValueError, match="fold assignment"):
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


@pytest.mark.parametrize("position", [0, -1, 26, True, "3", 3.0])
def test_invalid_modification_position(cif, position):
    with pytest.raises(ValueError, match="Invalid modified RNA position"):
        checker.coverage(cif, RNA, REFERENCE, checker.LAYOUT, rna_modifications={position: "5BU"})


@pytest.mark.parametrize("monomer", [None, 5, "", " ", " 5BU", "A", "C", "G", "U", "u"])
def test_invalid_modification_component(cif, monomer):
    with pytest.raises(ValueError, match="Invalid modified RNA component"):
        checker.coverage(cif, RNA, REFERENCE, checker.LAYOUT, rna_modifications={18: monomer})


def test_mixed_case_bromine_atom_at_ordinary_site(cif):
    cif["_atom_site.label_atom_id"][17] = cif["_atom_site.auth_atom_id"][17] = "Br"
    with pytest.raises(ValueError, match="bromine"):
        checker.crystal(cif, RNA, REFERENCE)
