"""Verify synthetic Puf4p inputs, 3BX2 chain assignments and private replay for #377, 2027-01-01 UTC."""

import gzip
import hashlib
import io
import json

import pytest
from Bio.PDB import MMCIFIO

from scripts.adhoc import verify_puf4_example as checker

# Invented polymers with the reference alanine at the annotated conflict (595).
RNA = "GCA" * 3
SEGMENT = "K" * 41 + "A" + "K" * 292 + "Q"
REFERENCE = "L" * 553 + SEGMENT
REPEATS = [(563, 598), (599, 634), (635, 671), (672, 707),
           (708, 743), (744, 783), (784, 821), (823, 861)]
DEPOSITS = ["3BWT", "3BX2", "3BX3"]
EXCEPTION_FIELDS = ("PDB_model_num polymer_flag occupancy_flag auth_asym_id auth_comp_id auth_seq_id "
                    "PDB_ins_code label_asym_id label_comp_id label_seq_id")


@pytest.fixture
def entry():
    def feature(kind, name, start, end, **extra):
        return {"type": kind, "description": name,
                "location": {"start": {"value": start, "modifier": "EXACT"},
                             "end": {"value": end, "modifier": "EXACT"}}, **extra}

    domain = feature("Domain", "PUM-HD", 539, 888, evidences=[
        {"evidenceCode": "ECO:0000255", "source": "PROSITE-ProRule", "id": "PRU00318"}])
    repeats = [feature("Repeat", f"Pumilio {i}", *span) for i, span in enumerate(REPEATS, 1)]
    conflict = feature("Sequence conflict", "in Ref. 1 and 2", 595, 595,
                       evidences=[{"evidenceCode": "ECO:0000305"}],
                       alternativeSequence={"originalSequence": "A", "alternativeSequences": ["R"]})
    return {
        "primaryAccession": "P25339", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"taxonId": 559292,
                     "scientificName": "Saccharomyces cerevisiae (strain ATCC 204508 / S288c)"},
        "genes": [{"geneName": {"value": "PUF4"}}], "comments": [],
        "entryAudit": {"entryVersion": 207, "sequenceVersion": 2},
        "sequence": {"length": 888, "value": REFERENCE}, "features": [domain, *repeats, conflict],
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "3BX2", "properties": [
            {"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "2.84 A"},
            {"key": "Chains", "value": "A/B=554-888"},
        ]}],
        "references": [{"citation": {"title": "Unrelated study", "citationCrossReferences": []}}],
    }


@pytest.fixture
def article():
    links = "".join(f"<AccessionNumber>{pdb}</AccessionNumber>" for pdb in DEPOSITS)
    return f"""<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>18327269</PMID>
    <Article><ArticleTitle>{checker.TITLE}</ArticleTitle><Abstract><AbstractText>
    Test crystal structures of yeast Puf4p with a 9-nucleotide RNA.</AbstractText></Abstract>
    <DataBankList><DataBank><DataBankName>PDB</DataBankName>
    <AccessionNumberList>{links}</AccessionNumberList></DataBank></DataBankList></Article>
    </MedlineCitation><PubmedData><ArticleIdList><ArticleId IdType="doi">10.1038/nsmb.1390</ArticleId>
    <ArticleId IdType="pubmed">18327269</ArticleId><ArticleId IdType="pmc">PMC2802072</ArticleId>
    <ArticleId IdType="mid">NIHMS44575</ArticleId></ArticleIdList></PubmedData>
    </PubmedArticle></PubmedArticleSet>""".encode()


def add(data, category, fields, *values):
    for field, value in zip(fields.split(), values, strict=True):
        data.setdefault(f"_{category}.{field}", []).append(str(value))


@pytest.fixture
def cif(monkeypatch, request):
    """Model each present residue with one atom. Chain B's last label is adjustable."""
    monkeypatch.setattr(checker, "RNA_SHA256", hashlib.sha256(RNA.encode()).hexdigest())
    data = {}
    add(data, "entry", "id", "3BX2")
    add(data, "exptl", "method", "X-RAY DIFFRACTION")
    add(data, "refine",
        "ls_d_res_high pdbx_method_to_determine_struct pdbx_starting_model ls_number_reflns_obs",
        "2.84", "MOLECULAR REPLACEMENT", "?", 32060)
    add(data, "reflns", "number_obs", 32060)
    add(data, "diffrn_detector", "pdbx_collection_date", "2007-07-10")
    add(data, "symmetry", "space_group_name_H-M", "P 21 21 21")
    add(data, "pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        "Structure model", 1, 2, "2024-02-21")
    add(data, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
        "primary", "18327269", "10.1038/nsmb.1390", checker.TITLE.rstrip("."))
    for row in ("1 polymer syn", "2 polymer man", "3 non-polymer syn", "4 non-polymer syn", "5 water nat"):
        add(data, "entity", "id type src_method", *row.split())
    add(data, "entity_src_gen", "entity_id pdbx_gene_src_gene pdbx_gene_src_ncbi_taxonomy_id "
        "pdbx_gene_src_scientific_name gene_src_strain pdbx_host_org_ncbi_taxonomy_id "
        "pdbx_host_org_scientific_name pdbx_host_org_strain",
        2, "PUF4", 4932, "Saccharomyces cerevisiae", "?", 562, "Escherichia coli", "?")
    for row in ((1, "UNP", "P25339", 2, "?", 554, SEGMENT), (2, "PDB", "3BX2", 1, "?", "?", "?")):
        add(data, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform "
            "pdbx_align_begin pdbx_seq_one_letter_code", *row)

    add(data, "pdbx_struct_oper_list", "id type", 1, "identity operation")
    for i, group in enumerate(("A,C,E,F,G,H,O,Q", "B,D,I,J,K,L,M,N,P,R"), 1):
        add(data, "pdbx_struct_assembly", "id details method_details oligomeric_count",
            i, "author_and_software_defined_assembly", "PISA", 2)
        add(data, "pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list", i, 1, group)
    fields = ("pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id label_seq_id auth_seq_id "
              "pdbx_PDB_ins_code label_comp_id auth_comp_id label_atom_id auth_atom_id occupancy "
              "group_PDB label_alt_id Cartn_x Cartn_y Cartn_z")
    for entity, mon, labels, atom in ((3, "SO4", "EFGHKLMN", "S"), (4, "NA", "IJ", "NA"),
                                      (5, "HOH", "OPQR", "O")):
        add(data, "pdbx_entity_nonpoly", "entity_id comp_id", entity, mon)
        for label in labels:
            add(data, "struct_asym", "id entity_id", label, entity)
            add(data, "atom_site", fields, 1, entity, label, "A", ".", 901, "?", mon, mon, atom, atom, 1,
                "HETATM", ".", 1, 2, 3)

    amino = {"K": "LYS", "A": "ALA", "Q": "GLN"}
    modeled = {"A": (1, 9), "B": (1, 9), "C": (7, 334), "D": (9, getattr(request, "param", 331))}
    for entity, kind, labels, authors, sequence, offset, first, ref, accession in (
        (1, "polyribonucleotide", "AB", "CD", RNA, 0, 3, 2, "3BX2"),
        (2, "polypeptide(L)", "CD", "AB", SEGMENT, 553, 1, 1, "P25339"),
    ):
        end = len(sequence)
        add(data, "entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can pdbx_target_identifier",
            entity, kind, ",".join(authors), sequence, sequence, "?")
        names = [amino[aa] for aa in sequence] if entity == 2 else list(sequence)
        for pos, mon in enumerate(names, 1):
            add(data, "entity_poly_seq", "entity_id num mon_id", entity, pos, mon)
        for i, (label, author) in enumerate(zip(labels, authors, strict=True), first):
            add(data, "struct_asym", "id entity_id", label, entity)
            add(data, "struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
                "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
                "pdbx_auth_seq_align_end", i, ref, "3BX2", author, 1, end, accession,
                1 + offset, end + offset, 1 + offset, end + offset)
            left, right = modeled[label]
            for pos, mon in enumerate(names, 1):
                number = pos + offset
                auth = (number, mon, mon) if left <= pos <= right else ("?", "?", "?")
                add(data, "pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                    "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code",
                    label, entity, pos, mon, number, *auth, author, ".")
                if not left <= pos <= right:
                    add(data, "pdbx_unobs_or_zero_occ_residues", EXCEPTION_FIELDS,
                        1, "Y", 1, author, mon, number, "?", label, mon, pos)
                    continue
                atom = "CA" if entity == 2 else "P"
                add(data, "atom_site", fields, 1, entity, label, author, pos, number, "?", mon, mon,
                    atom, atom, 1, "ATOM", ".", 1, 2, -1)
    return data


@pytest.fixture
def workspace(tmp_path, monkeypatch, entry, article, cif):
    directory = tmp_path.resolve() / "private"
    directory.mkdir(mode=0o700)
    writer, stream = MMCIFIO(), io.StringIO()
    writer.set_dict({"data_": "3BX2", **cif})
    writer.save(stream)
    body = json.dumps(entry).encode()
    release = b"x-uniprot-release: test_release\r\n"
    header = b"HTTP/2 200\r\n" + release + b"\r\n"
    manuscript = b"synthetic manuscript"

    def check_manuscript(data, rna):
        assert (data, rna) == (manuscript, RNA)

    monkeypatch.setattr(checker, "check_manuscript", check_manuscript)
    inputs = {checker.PDB: gzip.compress(stream.getvalue().encode()), checker.UNIPROT: body,
              checker.ARTICLE: article, checker.MANUSCRIPT: manuscript, checker.HEADER: header}
    for name, data in inputs.items():
        (directory / name).write_bytes(data)
        (directory / name).chmod(0o600)
        if name in checker.DIGESTS:
            monkeypatch.setitem(checker.DIGESTS, name, hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(checker, "HEADER_SHA256", hashlib.sha256(header).hexdigest())
    monkeypatch.setattr(checker, "RELEASE_AND_BODY", hashlib.sha256(release + body).hexdigest())
    return directory


def test_yeast_partner_and_private_save(workspace):
    preview = checker.run(workspace)
    path = workspace / "assessment.json"
    assert not path.exists()
    ex = preview["example"]
    study, ref, protein, rna = (ex[k] for k in ("study", "protein_reference", "assayed_protein", "rna"))
    assert (study["pmid"], study["pdb"], study["search_model_pdb"]) == ("18327269", "3BX2", "3BWT")
    assert study["related_deposits"] == DEPOSITS
    assert study["upstream_search_model_pdb"] == "1M8Z"
    assert study["atom_exception_table_present"] is False
    assert (ref["accession"], ref["taxon"]) == ("UniProtKB:P25339", "NCBITaxon:559292")
    assert ref["primary_study_listed"] is False and ref["displayed"] is None
    assert ref["sequence_conflict"] == {
        "position": 595, "reference": "A", "alternative": "R",
        "evidenceCode": "ECO:0000305", "deposit_matches_reference": True,
    }
    assert protein["source_strain"] is protein["assayed_isoform"] is None
    assert protein["source_taxon"] == "NCBITaxon:4932"
    assert protein["expression_host"] == "NCBITaxon:562"
    assert protein["reported_construct_span"] == [536, 888]
    assert protein["reported_extra_n_terminal_residues"] == 4
    assert protein["reference_span"] == protein["author_span"] == [554, 888]
    assert protein["reported_model_author_spans"] == {"A": [560, 887], "B": [562, 885]}
    assert protein["archive_model_author_spans"] == {"A": [560, 887], "B": [562, 884]}
    assert protein["matched_residues"] == 335
    assert protein["segment_sha256"] == hashlib.sha256(SEGMENT.encode()).hexdigest()
    assert protein["entity"] == "2" and rna["entity"] == "1" and rna["synthetic"] is True
    assert rna["taxon"] is rna["transcript"] is None
    assert rna["label_span"] == rna["author_span"] == [1, 9]
    assert rna["reported_disordered_5prime_bases_outside_deposit"] == 2
    assert rna["sequence_sha256"] == hashlib.sha256(RNA.encode()).hexdigest()
    assert ex["source_sha256"] == {
        name: hashlib.sha256((workspace / name).read_bytes()).hexdigest()
        for name in (checker.ARTICLE, checker.MANUSCRIPT, checker.PDB, checker.UNIPROT, checker.HEADER)
    }
    first, second = ex["assemblies"]
    for copy, p, r, left, right in ((first, "C", "A", 7, 334), (second, "D", "B", 9, 331)):
        assert (copy["protein"]["label_chain"], copy["protein"]["author_chain"]) == (p, r)
        assert (copy["rna"]["label_chain"], copy["rna"]["author_chain"]) == (r, p)
        assert copy["rna"]["with_coordinates"] == [[1, 9]] and not copy["rna"]["missing"]
        assert copy["protein"]["with_coordinates"] == [[left, right]]
        assert copy["protein"]["missing"] == [[1, left - 1], [right + 1, 335]]
        assert study["atom_exception_table_present"] is False
        for partner in ("protein", "rna"):
            assert copy[partner]["with_unobserved_atoms"] is None

    assert checker.run(workspace, apply=True) == preview
    payload, metadata = path.read_bytes(), path.stat()
    assert json.loads(payload) == preview and metadata.st_mode & 0o777 == 0o600
    assert RNA.encode() not in payload and SEGMENT.encode() not in payload
    assert checker.run(workspace, apply=True) == preview
    assert path.stat().st_ino == metadata.st_ino and path.read_bytes() == payload
    path.write_bytes(b"earlier")
    with pytest.raises(ValueError):
        checker.run(workspace, apply=True)
    assert path.read_bytes() == b"earlier"


@pytest.mark.parametrize("change", ["accession", "strain", "link", "construct", "pmid", "doi"])
def test_recheck_reference_and_absent_study_citation(entry, change):
    assert checker.reference(entry) == REFERENCE
    link = entry["uniProtKBCrossReferences"][0]
    if change == "accession":
        entry["primaryAccession"] = "Q14671"
    elif change == "strain":
        entry["organism"]["taxonId"] = 4932
    elif change == "link":
        link["id"] = "3BX3"
    elif change == "construct":
        link["properties"][-1]["value"] = "A/B=536-888"
    else:
        db, identifier = ("PubMed", "18327269") if change == "pmid" else ("DOI", "10.1038/nsmb.1390")
        ids = entry["references"][0]["citation"]["citationCrossReferences"]
        ids.append({"database": db, "id": identifier})
    with pytest.raises(ValueError):
        checker.reference(entry)


@pytest.mark.parametrize("change", ["sequence", "alternative", "position", "evidence", "missing"])
def test_reference_sequence_conflict(entry, change):
    conflict = entry["features"][-1]
    if change == "sequence":
        entry["sequence"]["value"] = REFERENCE[:594] + "R" + REFERENCE[595:]
    elif change == "alternative":
        conflict["alternativeSequence"]["alternativeSequences"] = ["K"]
    elif change == "position":
        for endpoint in conflict["location"].values():
            endpoint["value"] = 594
    elif change == "evidence":
        conflict["evidences"] = []
    else:
        entry["features"].pop()
    with pytest.raises(ValueError, match="sequence conflict"):
        checker.reference(entry)


@pytest.mark.parametrize("change", ["credit_repeat", "remove_domain_source", "drop_repeat", "shift", "span"])
def test_domain_evidence_does_not_transfer_to_repeats(entry, change):
    span = [554, 888]
    domain, *repeats = checker.check_repeats(entry, span)
    assert domain["reference_span"] == [539, 888]
    assert domain["evidences"] == entry["features"][0]["evidences"]
    assert [tuple(repeat["reference_span"]) for repeat in repeats] == REPEATS
    assert all(repeat["evidences"] == [] for repeat in repeats)
    features = entry["features"]
    if change == "credit_repeat":
        features[1]["evidences"] = features[0]["evidences"]
    elif change == "remove_domain_source":
        features[0].pop("evidences")
    elif change == "drop_repeat":
        features.pop(1)
    elif change == "shift":
        features[8]["location"]["start"]["value"] = 822
    else:
        span = [536, 888]
    with pytest.raises(ValueError):
        checker.check_repeats(entry, span)


@pytest.mark.parametrize(("field", "index", "wrong"), [
    ("entry.id", 0, "3BX3"), ("citation.pdbx_database_id_PubMed", 0, "21397187"),
    ("entity.src_method", 0, "man"), ("entity_src_gen.entity_id", 0, "1"),
    ("entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id", 0, "562"),
    ("entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id", 0, "559292"),
    ("entity_src_gen.gene_src_strain", 0, "S288c"),
    ("entity_src_gen.pdbx_host_org_ncbi_taxonomy_id", 0, "4932"),
    ("entity_src_gen.pdbx_host_org_scientific_name", 0, "Saccharomyces cerevisiae"),
    ("struct_ref.pdbx_db_accession", 0, "Q14671"), ("struct_ref.pdbx_seq_one_letter_code", 1, RNA),
    ("struct_ref.pdbx_align_begin", 0, "536"), ("struct_ref_seq.db_align_beg", -1, "536"),
    ("atom_site.auth_seq_id", -1, "885"), ("pdbx_unobs_or_zero_occ_residues.label_seq_id", -1, "331"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,D,E,F,G,H,O,Q"),
])
def test_conflicting_deposit(cif, field, index, wrong):
    column = cif["_" + field]
    assert column[index] != wrong
    column[index] = wrong
    with pytest.raises(ValueError):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE))


def test_no_synthetic_rna_source_taxon(cif):
    add(cif, "pdbx_entity_src_syn", "entity_id ncbi_taxonomy_id organism_scientific",
        1, 4932, "Saccharomyces cerevisiae")
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE)


def test_changed_synthetic_partner(cif):
    for field in ("_entity_poly.pdbx_seq_one_letter_code", "_entity_poly.pdbx_seq_one_letter_code_can"):
        cif[field][0] = RNA[:-1] + "U"
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE)


def test_deposit_must_match_even_unmodeled_residues(cif):
    assert checker.polymers(cif, REFERENCE) == (RNA, SEGMENT)
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE[:-1] + "K")


@pytest.mark.parametrize("cif", [332], indirect=True)
def test_do_not_extend_chain_b_to_paper_endpoint(cif):
    # Author B/885 is label D/332. All fixture tables agree on this extra residue.
    with pytest.raises(ValueError):
        checker.crystal(cif, RNA, SEGMENT)


def test_mixed_occupancy_without_atom_table(cif):
    # Keep the final modeled residue's positive CA and all residue-level annotations unchanged.
    for key, column in cif.items():
        if key.startswith("_atom_site."):
            column.append(column[-1])
    for field in ("label_atom_id", "auth_atom_id"):
        cif["_atom_site." + field][-1] = "CB"
    checker.crystal(cif, RNA, SEGMENT)
    cif["_atom_site.occupancy"][-1] = "0"
    with pytest.raises(ValueError, match="Recheck atom exceptions"):
        checker.crystal(cif, RNA, SEGMENT)


def test_unexpected_partial_residue_table(cif):
    add(cif, "pdbx_unobs_or_zero_occ_atoms", EXCEPTION_FIELDS + " auth_atom_id label_atom_id",
        1, "Y", 1, "A", "LYS", 560, "?", "C", "LYS", 7, "CB", "CB")
    with pytest.raises(ValueError):
        checker.crystal(cif, RNA, SEGMENT)


@pytest.mark.parametrize("target",
                         [b"18327269", b"PMC2802072", b"10.1038/nsmb.1390", b"3BX2", b"9-nucleotide"])
def test_pubmed_and_related_deposits(article, target):
    checker.check_article(article)
    assert target in article
    with pytest.raises(ValueError):
        checker.check_article(article.replace(target, b"other"))
