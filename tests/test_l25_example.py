"""Test 1DFU with invented polymers and a private two-excerpt fixture, #429, 2027-01-02 UTC."""

import gzip
import hashlib
import io
import json
import xml.etree.ElementTree as ET

import pytest
from Bio.PDB import MMCIFIO

from scripts.adhoc import verify_l25_example as checker

RNA, OTHER, REFERENCE = "U" * 19, "C" * 19, "L" * 94


@pytest.fixture
def entry(monkeypatch):
    monkeypatch.setattr(checker, "PROTEIN_SHA256", checker.digest(REFERENCE))
    monkeypatch.setattr(checker, "ALTERNATIVE_SHA256", checker.digest("K" * 11))
    return {
        "primaryAccession": "P68919", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"taxonId": 83333}, "genes": [{"geneName": {"value": "rplY"}}],
        "proteinDescription": {"recommendedName": {
            "fullName": {"value": "Large ribosomal subunit protein bL25"}}},
        "features": [
            {"type": "Chain", "featureId": "PRO_0000181478", "location": {
                "start": {"modifier": "EXACT", "value": 1}, "end": {"modifier": "EXACT", "value": 94},
            }},
            {"type": "Sequence conflict", "description": "in Ref. 6; AAA16413",
             "evidences": [{"evidenceCode": "ECO:0000305"}],
             "location": {"start": {"modifier": "EXACT", "value": 86},
                          "end": {"modifier": "EXACT", "value": 94}},
             "alternativeSequence": {"originalSequence": "L" * 9, "alternativeSequences": ["K" * 11]}},
        ],
        "entryAudit": {"entryVersion": 182, "sequenceVersion": 1}, "comments": [],
        "sequence": {"length": 94, "value": REFERENCE},
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1DFU", "properties": [
            {"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "1.80 A"},
            {"key": "Chains", "value": "P=1-94"},
        ]}],
        "references": [{"referencePositions": ["X-RAY CRYSTALLOGRAPHY BOUND TO A FRAGMENT OF 5S RRNA"],
                        "citation": {"title": checker.TITLE, "citationCrossReferences": [
                            {"database": "PubMed", "id": checker.PMID},
                            {"database": "DOI", "id": checker.DOI},
                        ]}}],
    }


@pytest.fixture
def article():
    return f"""<PubmedArticleSet><PubmedArticle>
    <MedlineCitation><PMID>{checker.PMID}</PMID><Article><ArticleTitle>{checker.TITLE}</ArticleTitle>
    <Abstract><AbstractText>Test ribosomal protein L25 bound to an 18-base pair portion of 5S ribosomal RNA.
    A loop E observation at 1.8-A resolution.</AbstractText></Abstract></Article></MedlineCitation>
    <PubmedData><ArticleIdList><ArticleId IdType="doi">{checker.DOI}</ArticleId>
    <ArticleId IdType="pmc">{checker.PMCID}</ArticleId><ArticleId IdType="pubmed">{checker.PMID}</ArticleId>
    </ArticleIdList></PubmedData></PubmedArticle></PubmedArticleSet>""".encode()


@pytest.fixture
def extract(monkeypatch):
    excerpts = ["Synthetic duplex statement", "Synthetic unpaired end statement"]
    monkeypatch.setattr(checker, "EXCERPT_SHA256", tuple(map(checker.digest, excerpts)))
    return json.dumps({
        "pmcid": checker.PMCID, "pmid": checker.PMID, "doi": checker.DOI, "section": checker.SECTION,
        "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC15747/",
        "representation": "Two selected excerpts from consecutive paragraphs of the rendered PMC article",
        "excerpts": excerpts,
    }).encode()


@pytest.fixture
def cif(monkeypatch):
    monkeypatch.setattr(checker, "RNA_SHA256", {"1": checker.digest(RNA), "2": checker.digest(OTHER)})
    data = {}

    def add(category, fields, *values):
        for field, value in zip(fields.split(), values, strict=True):
            data.setdefault(f"_{category}.{field}", []).append(str(value))

    add("entry", "id", "1DFU")
    add("exptl", "method", "X-RAY DIFFRACTION")
    add("refine", "ls_d_res_high", "1.8")
    add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        "Structure model", 1, 3, "2024-02-07")
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
        "primary", checker.PMID, checker.DOI, checker.TITLE)
    for row in ("1 polymer syn", "2 polymer syn", "3 polymer man", "4 non-polymer syn", "5 water nat"):
        add("entity", "id type src_method", *row.split())
    add("entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id pdbx_host_org_ncbi_taxonomy_id",
        3, 562, 562)
    for key in (1, 2):
        add("pdbx_entity_src_syn", "entity_id ncbi_taxonomy_id", key, "?")
    add("pdbx_struct_oper_list", "id type", 1, "identity operation")
    add("pdbx_struct_assembly", "id details oligomeric_details oligomeric_count",
        1, "author_defined_assembly", "trimeric", 3)
    add("pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list", 1, 1, "A,B,C,D,E,F,G,H,I,J,K")
    fields = ("pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id label_seq_id auth_seq_id "
              "pdbx_PDB_ins_code label_comp_id auth_comp_id label_atom_id auth_atom_id occupancy "
              "group_PDB label_alt_id Cartn_x Cartn_y Cartn_z")
    for entity, labels, mon, atom in ((4, "DEFGH", "MG", "MG"), (5, "IJK", "HOH", "O")):
        add("pdbx_entity_nonpoly", "entity_id comp_id", entity, mon)
        for label in labels:
            add("struct_asym", "id entity_id", label, entity)
            add("atom_site", fields, 1, entity, label, "P", ".", 200, "?", mon, mon, atom, atom,
                1, "HETATM", ".", 1, 2, 3)
    for entity, label, author, sequence, ref, start in (
        (1, "A", "M", RNA, 2, 91), (2, "B", "N", OTHER, 3, 68), (3, "C", "P", REFERENCE, 1, 1),
    ):
        kind, db, accession, atom = (("polypeptide(L)", "UNP", "P68919", "CA") if entity == 3
                                     else ("polyribonucleotide", "PDB", "1DFU", "P"))
        end = start + len(sequence) - 1
        add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can pdbx_target_identifier nstd_monomer",
            entity, kind, author, sequence, sequence, "?", "no")
        add("struct_asym", "id entity_id", label, entity)
        add("struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform pdbx_align_begin "
            "pdbx_seq_one_letter_code", ref, db, accession, entity, "?", "?", "?")
        add("struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
            "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
            "pdbx_auth_seq_align_end",
            ref, ref, "1DFU", author, 1, len(sequence), accession, start, end, start, end)
        add("struct_ref_seq", "pdbx_seq_align_beg_ins_code pdbx_seq_align_end_ins_code "
            "pdbx_db_align_beg_ins_code pdbx_db_align_end_ins_code", "?", "?", "?", "?")
        for pos, base in enumerate(sequence, 1):
            mon, number = "LEU" if entity == 3 else base, pos + start - 1
            add("entity_poly_seq", "entity_id num mon_id", entity, pos, mon)
            add("pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code",
                label, entity, pos, mon, number, number, mon, mon, author, ".")
            add("atom_site", fields, 1, entity, label, author, pos, number, "?", mon, mon,
                atom, atom, 1, "ATOM", ".", 1, 2, -1)
    return data


@pytest.fixture
def workspace(tmp_path, monkeypatch, entry, article, extract, cif):
    path = tmp_path.resolve() / "private"
    path.mkdir(mode=0o700)
    writer, stream = MMCIFIO(), io.StringIO()
    writer.set_dict({"data_": "1DFU", **cif})
    writer.save(stream)
    body = json.dumps(entry).encode()
    release = b"x-uniprot-release: test_release\r\n"
    header = b"HTTP/2 200\r\n" + release + b"\r\n"
    inputs = {checker.PDB: gzip.compress(stream.getvalue().encode()), checker.UNIPROT: body,
              checker.ARTICLE: article, checker.HEADER: header, checker.RESULTS: extract}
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
    assert protein["matched_residues"] == 94 and "differences" not in protein
    assert protein["reference_span"] == [1, 94] and protein["segment_sha256"] == ref["sequence_sha256"]
    assert ref["reported_conflict"]["reference_span"] == [86, 94]
    assert rna["taxon"] is rna["transcript"] is protein["assayed_isoform"] is None
    assert rna["reported_duplex"] == {
        "motif": "loop E", "base_pairs": 18, "unpaired_3prime_per_strand": 1, "scope": "crystal",
        "abstract": "PMID:10696113", "results": "PMC15747",
    }
    assert len(rna["strands"]) == 2 and "sequence_sha256" not in rna
    assembly, = example["assemblies"]
    expected = (("A", "M", [91, 109], RNA), ("B", "N", [68, 86], OTHER))
    for i, (label, author, span, sequence) in enumerate(expected):
        strand = rna["strands"][i]
        assert strand["entity"] == str(i + 1)
        assert strand["author_span"] == span and strand["label_span"] == [1, 19]
        assert strand["sequence_sha256"] == hashlib.sha256(sequence.encode()).hexdigest()
        coverage = assembly["rna_strands"][i]
        assert coverage["label_chain"] == strand["label_chain"] == label
        assert coverage["author_chain"] == strand["author_chain"] == author
        assert coverage["any_positive_occupancy"] == [[1, 19]]
        assert coverage["with_unobserved_atoms"] is None
    assert assembly["protein"]["any_positive_occupancy"] == [[1, 94]]
    for sequence in (RNA, OTHER, REFERENCE):
        assert sequence not in json.dumps(example)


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
    ("entry.id", 0, "1I6U"), ("citation.pdbx_database_id_PubMed", 0, "0"), ("citation.title", 0, "other"),
    ("pdbx_audit_revision_history.minor_revision", 0, "2"), ("entity.src_method", 1, "nat"),
    ("entity_src_gen.pdbx_host_org_ncbi_taxonomy_id", 0, "83333"),
    ("pdbx_entity_src_syn.ncbi_taxonomy_id", 0, "562"),
    ("entity_poly.pdbx_strand_id", 1, "M"), ("entity_poly_seq.mon_id", 19, "U"),
    ("struct_ref_seq.db_align_beg", 1, "91"), ("struct_ref_seq.pdbx_auth_seq_align_end", 0, "108"),
    ("struct_ref_seq.pdbx_db_align_end_ins_code", 1, "A"), ("struct_ref.pdbx_db_accession", 2, "1DFU"),
    ("pdbx_poly_seq_scheme.auth_seq_num", 19, "91"), ("pdbx_poly_seq_scheme.auth_seq_num", 37, "85"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,C,D,E,F,G,H,I,J,K"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,A,C,D,E,F,G,H,I,J,K"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,B,C,D,E,F,G,I,J,K"),
    ("pdbx_struct_assembly.oligomeric_count", 0, "2"), ("pdbx_struct_assembly_gen.oper_expression", 0, "2"),
    ("atom_site.auth_asym_id", 27, "M"), ("atom_site.occupancy", 45, "0"),
    ("atom_site.group_PDB", 27, "HETATM"), ("atom_site.label_entity_id", 45, "1"),
])
def test_inconsistent_deposit(cif, field, index, bad):
    cells = cif["_" + field]
    assert cells[index] != bad
    cells[index] = bad
    with pytest.raises(ValueError):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE), REFERENCE)


@pytest.mark.parametrize("category", [
    "pdbx_unobs_or_zero_occ_residues", "pdbx_unobs_or_zero_occ_atoms", "struct_ref_seq_dif",
])
def test_unexpected_annotations(cif, category):
    cif["_" + category + ".id"] = ["1"]
    with pytest.raises(ValueError):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE), REFERENCE)


@pytest.mark.parametrize("index,position", [(26, 18), (45, 37), (-1, -1)])
def test_missing_terminal_coordinate(cif, index, position):
    for key, cells in cif.items():
        if key.startswith("_atom_site."):
            cells.pop(index)
    with pytest.raises(ValueError, match="pdbx_poly_seq_scheme"):
        checker.crystal(cif, RNA, OTHER, REFERENCE)
    for field in ("auth_seq_num", "pdb_mon_id", "auth_mon_id"):
        cif["_pdbx_poly_seq_scheme." + field][position] = "?"
    with pytest.raises(ValueError, match="residue coverage"):
        checker.crystal(cif, RNA, OTHER, REFERENCE)


@pytest.mark.parametrize("entity,replacement", [(0, OTHER), (1, RNA), (1, OTHER[:-1]), (2, "K" * 94)])
def test_wrong_complete_polymer(cif, entity, replacement):
    for suffix in ("", "_can"):
        cif["_entity_poly.pdbx_seq_one_letter_code" + suffix][entity] = replacement
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE)


@pytest.mark.parametrize("change", ["ref", "chains", "study", "span", "original", "alternate", "evidence"])
def test_uniprot_conflict_is_separate(entry, change):
    assert checker.reference(entry) == REFERENCE
    conflict = entry["features"][1]
    if change == "ref":
        entry["sequence"]["value"] = "K" * 94
    elif change == "chains":
        entry["uniProtKBCrossReferences"][0]["properties"][2]["value"] = "P=1-93"
    elif change == "study":
        entry["references"][0]["referencePositions"] = ["PREFERENCE"]
    elif change == "span":
        conflict["location"]["start"]["value"] = 85
    elif change == "original":
        conflict["alternativeSequence"]["originalSequence"] = "M" * 9
    elif change == "alternate":
        conflict["alternativeSequence"]["alternativeSequences"] = ["A" * 11]
    else:
        conflict["evidences"] = []
    with pytest.raises(ValueError):
        checker.reference(entry)


@pytest.mark.parametrize("extra", ["Chain", "Domain"])
def test_extra_uniprot_feature(entry, extra):
    entry["features"].append({"type": extra, "location": entry["features"][0]["location"]})
    with pytest.raises(ValueError, match="chain, domains and conflict"):
        checker.reference(entry)


@pytest.mark.parametrize("path", [
    "MedlineCitation/PMID", "MedlineCitation/Article/ArticleTitle",
    "MedlineCitation/Article/Abstract/AbstractText",
    "PubmedData/ArticleIdList/ArticleId[@IdType='pmc']", "PubmedData/ArticleIdList/ArticleId[@IdType='doi']",
])
def test_primary_identifiers_and_abstract(article, extract, path):
    checker.check_article(article, extract)
    root = ET.fromstring(article)
    root.find("PubmedArticle/" + path).text = "unknown"
    with pytest.raises(ValueError):
        checker.check_article(ET.tostring(root), extract)


@pytest.mark.parametrize("field", ["pmid", "pmcid", "doi", "section", "url", "representation", "excerpts"])
def test_misattributed_results(article, extract, field):
    data = json.loads(extract)
    data[field] = "other" if field != "excerpts" else list(reversed(data["excerpts"]))
    with pytest.raises(ValueError, match="Results"):
        checker.check_article(article, json.dumps(data).encode())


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
