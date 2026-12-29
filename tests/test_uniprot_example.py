"""Synthetic source checks for #213, 2026-12-29 UTC. No downloaded records."""

import hashlib
import json

import pytest

from scripts.adhoc import verify_uniprot_example as pilot

# Distinct boundary markers expose off-by-one slicing.
SEGMENT = "L" + "A" * 86 + "R"
REFERENCE = "Z" * 108 + SEGMENT + "Y" * 201
PROTEIN = "Z" * 21 + SEGMENT
RNA = "N" * 7


def entry():
    return {
        "primaryAccession": "Q9NWB1", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "entryAudit": {"entryVersion": 200, "sequenceVersion": 2},
        "genes": [{"geneName": {"value": "RBFOX1"}}], "organism": {"taxonId": 9606},
        "sequence": {"value": REFERENCE, "length": 397},
        "comments": [{"commentType": "ALTERNATIVE PRODUCTS", "isoforms": [
            {"isoformIds": ["Q9NWB1-1"], "isoformSequenceStatus": "Displayed"},
        ]}],
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "2ERR", "properties": [
            {"key": "Method", "value": "NMR"}, {"key": "Chains", "value": "A=109-196"},
        ]}],
        "references": [{
            "citation": {"citationCrossReferences": [
                {"database": "PubMed", "id": pilot.PMID}, {"database": "DOI", "id": pilot.DOI},
            ]},
            "referencePositions": ["STRUCTURE BY NMR OF 109-196 IN COMPLEX WITH RNA"],
        }],
    }


def article():
    return f"""<PubmedArticleSet><PubmedArticle>
    <MedlineCitation><PMID>{pilot.PMID}</PMID><Article><Abstract><AbstractText>
    The solution structure of the Fox-1 RNA binding domain (RBD) in complex with {RNA}.
    </AbstractText></Abstract></Article></MedlineCitation>
    <PubmedData><ArticleIdList><ArticleId IdType="doi">{pilot.DOI}</ArticleId>
    <ArticleId IdType="pubmed">{pilot.PMID}</ArticleId></ArticleIdList>
    <ReferenceList><Reference><ArticleIdList>
    <ArticleId IdType="pubmed">{pilot.PMID}</ArticleId>
    </ArticleIdList></Reference></ReferenceList></PubmedData></PubmedArticle></PubmedArticleSet>""".encode()


def archive():
    data = {"_entry.id": ["2ERR"], "_exptl.method": ["SOLUTION NMR"]}

    def add(category, fields, records):
        for key, column in zip(fields.split(), zip(*records, strict=True), strict=True):
            data[f"_{category}.{key}"] = list(column)

    add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        [("Structure model", "1", "4", "2024-05-22")])
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI", [("primary", pilot.PMID, pilot.DOI)])
    add("entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", [("2", "9606")])
    add("entity", "id src_method", [("1", "syn"), ("2", "man")])
    add("pdbx_entity_src_syn", "entity_id organism_scientific organism_common_name ncbi_taxonomy_id details",
        [("1", "?", "?", "?", "This sequence occurs naturally in humans.")])
    data["_entity_poly.pdbx_target_identifier"] = ["?", "?"]
    add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code_can pdbx_seq_one_letter_code",
        [("1", "polyribonucleotide", "B", RNA, RNA), ("2", "polypeptide(L)", "A", PROTEIN, PROTEIN)])
    add("struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform",
        [("1", "UNP", "Q9NWB1", "2", "?"), ("2", "PDB", "2ERR", "1", "?")])
    add("struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg seq_align_end "
        "pdbx_db_accession db_align_beg db_align_end",
        [("1", "1", "2ERR", "A", "22", "109", "Q9NWB1", "109", "196"),
         ("2", "2", "2ERR", "B", "1", "7", "2ERR", "197", "203")])
    add("struct_ref_seq_dif", "align_id pdbx_pdb_strand_id seq_num details",
        [("1", "A", str(i), "expression tag") for i in range(1, 22)])
    return data


def models():
    ids = []
    for model in range(1, 31):
        ids.extend((str(model), "1", "A", "B", str(i - 196), str(i), "?") for i in range(197, 204))
        ids.extend((str(model), "2", "B", "A", str(i - 87), str(i), "?") for i in range(109, 197))
    fields = "pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id label_seq_id auth_seq_id"
    data = {f"_atom_site.{k}": list(v) for k, v in zip(
        (fields + " pdbx_PDB_ins_code").split(), zip(*ids, strict=True), strict=True
    )}
    names = (["N"] * 7 + ["LEU"] + ["ALA"] * 86 + ["ARG"]) * 30
    data["_atom_site.label_comp_id"] = names.copy()
    data["_atom_site.auth_comp_id"] = names.copy()
    return data


@pytest.mark.parametrize("path,new", [
    (("primaryAccession",), "O43251"), (("organism", "taxonId"), 10090),
    (("comments", 0, "isoforms", 0, "isoformIds"), ["Q9NWB1-2"]),
    (("genes", 0, "geneName", "value"), "RBFOX2"),
    (("uniProtKBCrossReferences", 0, "properties", 1, "value"), "B=109-196"),
    (("uniProtKBCrossReferences", 0, "properties", 1, "value"), "A=110-197"),
    (("entryAudit", "sequenceVersion"), 1), (("entryAudit", "entryVersion"), 199),
    (("uniProtKBCrossReferences", 0, "properties", 0, "value"), "X-ray"),
    (("references", 0, "citation", "citationCrossReferences", 0, "id"), "23846655"),
    (("references", 0, "citation", "citationCrossReferences", 1, "id"), "other"),
    (("references", 0, "referencePositions"), ["FUNCTION"]),
])
def test_reject_incorrect_reference(path, new):
    altered = entry()
    parent = altered
    for key in path[:-1]:
        parent = parent[key]
    assert parent[path[-1]] != new
    parent[path[-1]] = new
    with pytest.raises(ValueError):
        pilot.reference(altered)


def test_duplicate_annotations():
    with pytest.raises(ValueError, match="Repeated UniProtKB JSON key"):
        json.loads('{"id":1,"id":2}', object_pairs_hook=pilot.unique_keys)


@pytest.mark.parametrize("field,index,value", [
    ("_struct_ref_seq.db_align_beg", 0, "108"), ("_struct_ref_seq.seq_align_end", 0, "108"),
    ("_struct_ref_seq.pdbx_strand_id", 0, "B"), ("_struct_ref.pdbx_db_isoform", 0, "Q9NWB1-2"),
    ("_struct_ref_seq_dif.details", -1, "conflict"), ("_entity_poly.pdbx_strand_id", 0, "A"),
    ("_entity.src_method", 0, "man"), ("_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id", 0, "10090"),
    ("_pdbx_entity_src_syn.ncbi_taxonomy_id", 0, "9606"),
    ("_pdbx_entity_src_syn.organism_scientific", 0, "Homo sapiens"),
    ("_entity_poly.pdbx_target_identifier", 0, "transcript"),
    ("_struct_ref.db_name", 1, "GB"), ("_struct_ref_seq.pdbx_db_accession", 1, "transcript"),
    ("_citation.id", 0, "other"), ("_pdbx_audit_revision_history.minor_revision", 0, "5"),
    ("_entity_poly.pdbx_seq_one_letter_code", 1, PROTEIN[:-1] + "(UNK)"),
])
def test_check_chain_and_evidence_identity(field, index, value):
    cif = archive()
    cif[field][index] = value
    with pytest.raises(ValueError):
        pilot.complex_chains(cif, REFERENCE)


@pytest.mark.parametrize("category", ["struct_ref", "struct_ref_seq"])
def test_unexpected_additional_reference(category):
    cif = archive()
    for name, values in cif.items():
        if name.startswith(f"_{category}."):
            values.append(values[-1])
    cif[f"_{category}.pdbx_db_accession"][-1] = "unexpected"
    with pytest.raises(ValueError, match="reference|aligned"):
        pilot.complex_chains(cif, REFERENCE)


@pytest.mark.parametrize("minor", ["4", "5", "10"])
def test_first_row_can_be_newer_or_duplicated(minor):
    cif = archive()
    for name, values in cif.items():
        if name.startswith("_pdbx_audit_revision_history."):
            values.insert(0, values[-1])
    cif["_pdbx_audit_revision_history.minor_revision"][0] = minor
    with pytest.raises(ValueError, match="2ERR"):
        pilot.complex_chains(cif, REFERENCE)


@pytest.mark.parametrize("index", [108, 143, 195])
def test_check_all_reference_positions(index):
    with pytest.raises(ValueError, match="correspondence"):
        pilot.complex_chains(archive(), REFERENCE[:index] + "*" + REFERENCE[index + 1:])


@pytest.mark.parametrize("field", ["auth_asym_id", "label_asym_id", "auth_seq_id", "pdbx_PDB_model_num"])
def test_last_conformer_still_matters(field):
    cif = models()
    cif[f"_atom_site.{field}"][-1] = "other"
    with pytest.raises(ValueError, match="conformer"):
        pilot.check_models(cif, RNA, SEGMENT)


@pytest.mark.parametrize("field", ["auth_comp_id", "label_comp_id"])
@pytest.mark.parametrize("index", [0, 7, -1])
def test_residue_names_in_both_partners(field, index):
    cif = models()
    cif[f"_atom_site.{field}"][index] = "OTHER"
    with pytest.raises(ValueError, match="conformer"):
        pilot.check_models(cif, RNA, SEGMENT)


@pytest.mark.parametrize("kind", ["abstract", "pmid", "doi", "only_bibliography"])
def test_primary_paper(kind):
    xml = article()
    if kind == "abstract":
        xml = xml.replace(RNA.encode(), b"other")
    elif kind == "pmid":
        xml = xml.replace(pilot.PMID.encode(), b"1", 1)
    elif kind == "doi":
        xml = xml.replace(pilot.DOI.encode(), b"other")
    else:
        xml = xml.replace(b'IdType="pubmed"', b'IdType="other"', 1)
    with pytest.raises(ValueError):
        pilot.citation(xml, RNA)


def test_private_example(tmp_path, monkeypatch):
    directory = tmp_path.resolve() / "private"
    directory.mkdir(mode=0o700)
    data = {pilot.UNIPROT: json.dumps(entry()).encode(), pilot.PDB: b"cif", pilot.ARTICLE: article()}
    for name, raw in data.items():
        (directory / name).write_bytes(raw)
        (directory / name).chmod(0o600)
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(raw).hexdigest())
    monkeypatch.setattr(pilot, "read_cif", lambda _: {**archive(), **models()})
    monkeypatch.setattr(pilot, "DIRECTORY", directory)
    out = directory / "assessment.json"
    pilot.main([])
    with pytest.raises(SystemExit):
        pilot.main(["--a"])
    assert not out.exists()
    pilot.main(["--apply"])
    inode = out.stat().st_ino
    result = json.loads(out.read_bytes())
    assert pilot.run(directory, apply=True) == result
    assert out.stat().st_ino == inode
    assert result["coordinates"] == "one-based inclusive"
    assert result["reference"] == {
        "accession": "UniProtKB:Q9NWB1", "release": "2026_04", "entry_version": 200,
        "displayed": "Q9NWB1-1", "sequence_version": 2, "taxon": "NCBITaxon:9606", "length": 397,
        "sequence_sha256": hashlib.sha256(REFERENCE.encode()).hexdigest(),
    }
    assert result["protein"] == {
        "entity": "2", "author_chain": "A", "label_chain": "B", "reference_span": [109, 196],
        "author_span": [109, 196], "label_span": [22, 109], "excluded_tag_label_span": [1, 21],
        "matched_residues": 88, "segment_sha256": hashlib.sha256(SEGMENT.encode()).hexdigest(),
        "assayed_isoform": None,
    }
    assert result["rna"] == {
        "entity": "1", "author_chain": "B", "label_chain": "A", "label_span": [1, 7],
        "author_span": [197, 203], "synthetic": True, "transcript": None,
        "sequence_sha256": hashlib.sha256(RNA.encode()).hexdigest(),
    }
    assert all(s not in out.read_text() for s in (RNA, SEGMENT))
    for name, raw in data.items():
        (directory / name).write_bytes(b"changed")
        with pytest.raises(ValueError, match="SHA-256"):
            pilot.run(directory, apply=True)
        (directory / name).write_bytes(raw)
    assert json.loads(out.read_bytes()) == result
    out.write_text("existing")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(directory, apply=True)
    assert out.read_text() == "existing"
