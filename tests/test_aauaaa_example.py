"""Test #434, #452 and #453 using artificial polymers, citations and UniProt records, 2027-01-02 UTC."""

import hashlib
import json

import pytest
from test_screen_partner_candidates import synthetic

from scripts.adhoc import verify_aauaaa_example as example
from scripts.adhoc import verify_partner_series as series
from scripts.adhoc.partner_crystal import EXCEPTION_FIELDS


def deposit(pdb):
    cif = synthetic(pdb)

    def add(category, fields, *values):
        for field, value in zip(fields.split(), values, strict=True):
            cif.setdefault(f"_{category}.{field}", []).append(str(value))

    revision = (2, "2024-03-13") if pdb == "6DNH" else (1, "2024-06-12")
    add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        "Structure model", 1, *revision)
    variant = pdb == "8E3I"
    rna = 3 if variant else 4
    if variant:
        for column in ("pdbx_seq_one_letter_code", "pdbx_seq_one_letter_code_can"):
            cif["_entity_poly." + column][2] = "G" + "AUUAAA" + "C" + "G" * 3
        add("pdbx_database_related", "db_name db_id content_type",
            "EMDB", "EMD-27866", "associated EM volume")
        add("em_3d_fitting", "entry_id id", pdb, 1)
        add("em_3d_fitting_list", "3d_fitting_id source_name pdb_entry_id type", 1, "PDB", "6DNH",
            "experimental model")
    for number in range(1, 6):
        method = "syn" if number in (rna, 5) else "man"
        add("entity", "id type src_method", number, "non-polymer" if number == 5 else "polymer", method)
    add("pdbx_entity_src_syn", "entity_id pdbx_beg_seq_num pdbx_end_seq_num ncbi_taxonomy_id",
        rna, 1, 11 if variant else 17, 9606 if variant else 10633)
    cif["_struct_ref_seq.align_id"] = list("1234")
    cif["_struct_ref_seq.pdbx_auth_seq_align_beg"] = ["1", "1", "1", "-6"]
    cif["_struct_ref_seq.pdbx_auth_seq_align_end"] = ["1443", "572", "244", "10"]
    add("exptl", "method", "ELECTRON MICROSCOPY")
    if variant:
        cif["_struct_ref_seq.pdbx_auth_seq_align_beg"] = ["1", "1", "0", "1"]
        cif["_struct_ref_seq.pdbx_auth_seq_align_end"] = ["1443", "244", "10", "572"]
        add("em_3d_reconstruction", "resolution", "2.53")
        add("citation", "pdbx_database_id_DOI title", "10.1261/rna.079322.122",
            "Molecular basis for the recognition of the AUUAAA polyadenylation signal by mPSF.")
    else:
        add("em_3d_reconstruction", "resolution", "3.4")
        add("citation", "pdbx_database_id_DOI title", example.DOI, example.TITLE)
    add("pdbx_struct_oper_list", "id type", 1, "identity operation")
    add("pdbx_struct_assembly", "id details oligomeric_details oligomeric_count",
        1, "author_defined_assembly", "tetrameric", 4)
    add("pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list", 1, 1, "A,B,C,D,E,F,G")
    for label, entity in zip("ABCDEFG", "1234555", strict=True):
        add("struct_asym", "id entity_id", label, entity)
    add("pdbx_entity_nonpoly", "entity_id comp_id", 5, "ZN")
    for key in list(cif):
        if key.startswith("_atom_site."):
            del cif[key]

    def site(entity, label, author, pos, number, mon, atom="X"):
        add("atom_site", "label_atom_id auth_atom_id", atom, atom)
        add("atom_site", "pdbx_PDB_model_num group_PDB label_entity_id label_asym_id auth_asym_id "
            "label_seq_id auth_seq_id pdbx_PDB_ins_code label_comp_id auth_comp_id label_alt_id "
            "occupancy Cartn_x Cartn_y Cartn_z", 1, "HETATM" if entity == 5 else "ATOM", entity, label,
            author, pos, number, "?", mon, mon, ".", 1, 0, 1, 2)

    amino = {"R": "ARG", "K": "LYS", "L": "LEU", "V": "VAL"}
    layout = [
        ("A", "A", 0, range(2, 1444)), ("B", "B", -15, range(57, 433)),
        ("C", "C", -1, range(1, 118)), ("D", "E", -7, range(8, 15)),
    ]
    if variant:
        layout = [
            ("A", "A", 0, range(2, 1444)), ("B", "C", -1, range(1, 118)),
            ("C", "E", -1, range(2, 9)), ("D", "B", 0, range(42, 418)),
        ]
    for entity, (label, strand, offset, observed) in enumerate(layout, 1):
        for i, letter in enumerate(cif["_entity_poly.pdbx_seq_one_letter_code"][entity - 1], 1):
            mon = letter if entity == rna else amino[letter]
            add("entity_poly_seq", "entity_id num mon_id", entity, i, mon)
            if strand in "BC" and i + offset <= 0:
                add("struct_ref_seq_dif", "align_id pdbx_pdb_id_code mon_id pdbx_pdb_strand_id seq_num "
                    "pdbx_seq_db_name pdbx_seq_db_accession_code db_mon_id pdbx_seq_db_seq_num details "
                    "pdbx_auth_seq_num", entity, pdb, mon, strand, i, "UNP",
                    "O95639" if strand == "C" else "Q9C0J8", "?", "?", "expression tag", i + offset)
            if variant and label == "C" and i == 8:
                for atom in ("P", "OP1", "OP2", "O5'"):
                    site(entity, label, strand, i, i + offset, mon, atom)
                for atom in ("C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'",
                             "N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6"):
                    add("pdbx_unobs_or_zero_occ_atoms", EXCEPTION_FIELDS + " label_atom_id auth_atom_id "
                        "label_alt_id", 1, "Y", 1, "E", "C", 7, "?", "C", "C", 8, atom, atom, "?")
            elif i in observed:
                site(entity, label, strand, i, i + offset, mon)
            else:
                add("pdbx_unobs_or_zero_occ_residues", EXCEPTION_FIELDS, 1, "Y", 1, strand, mon,
                    i + offset, "?", label, mon, i)
    for label in "EFG":
        site(5, label, "C", ".", 300, "ZN")
    return cif


def entry(identifier):
    sequence, version, sv, chains = {
        "Q10570": ("K" * 1443, 209, 2, "A=1-1443"),
        "Q9C0J8": ("L" * 1336, 198, 2, "B=1-572"),
        "O95639": ("V" * 190 + "G" * 25 + "V" * 54, 204, 1, "C=1-269"),
    }[identifier]
    products, features = [], []
    if identifier != "Q10570":
        products.append({"isoformIds": [identifier + "-1"], "isoformSequenceStatus": "Displayed"})
    if identifier == "O95639":
        products.append({"isoformIds": ["O95639-2"], "isoformSequenceStatus": "Described",
                         "sequenceIds": ["VSP_008601"]})
        features.append({"featureId": "VSP_008601", "type": "Alternative sequence", "location": {
            "start": {"modifier": "EXACT", "value": 191}, "end": {"modifier": "EXACT", "value": 215},
        }})
    gene, name, alternative = {
        "Q10570": ("CPSF1", "Cleavage and polyadenylation specificity factor subunit 1",
                   "Cleavage and polyadenylation specificity factor 160 kDa subunit"),
        "Q9C0J8": ("WDR33", "pre-mRNA 3' end processing protein WDR33", "WD repeat-containing protein 33"),
        "O95639": ("CPSF4", "Cleavage and polyadenylation specificity factor subunit 4",
                   "Cleavage and polyadenylation specificity factor 30 kDa subunit"),
    }[identifier]
    return {"uniProtkbId": gene + "_HUMAN", "genes": [{"geneName": {"value": gene}}],
            "proteinDescription": {"recommendedName": {"fullName": {"value": name}},
                                   "alternativeNames": [{"fullName": {"value": alternative}}]},
            "primaryAccession": identifier, "entryType": "UniProtKB reviewed (Swiss-Prot)",
            "organism": {"taxonId": 9606}, "entryAudit": {"entryVersion": version, "sequenceVersion": sv},
            "sequence": {"length": len(sequence), "value": sequence}, "features": features,
            "comments": [{"commentType": "ALTERNATIVE PRODUCTS", "isoforms": products}] if products else [],
            "uniProtKBCrossReferences": [{"database": "PDB", "id": "6DNH", "properties": [
                {"key": "Method", "value": "EM"}, {"key": "Chains", "value": chains},
                {"key": "Resolution", "value": "3.40 A"}]},
                {"database": "PDB", "id": "8E3I", "properties": [
                    {"key": "Method", "value": "EM"}, {"key": "Chains", "value": chains},
                    {"key": "Resolution", "value": "2.53 A"}]}]}


def article(pmid, doi, title, abstract):
    pmc = "PMC9745836" if pmid == "36130077" else "PMC5816196"
    return (f"<Set><PubmedArticle><MedlineCitation><PMID>{pmid}</PMID><Article>"
            f"<ArticleTitle>{title}</ArticleTitle><Abstract><AbstractText>{abstract}</AbstractText>"
            "</Abstract></Article></MedlineCitation><PubmedData><ArticleIdList>"
            f'<ArticleId IdType="pubmed">{pmid}</ArticleId><ArticleId IdType="doi">{doi}</ArticleId>'
            f'<ArticleId IdType="pmc">{pmc}</ArticleId></ArticleIdList></PubmedData>'
            "</PubmedArticle></Set>")


def prepare(root, monkeypatch):
    folder = root / "partner434"
    folder.mkdir(mode=0o700)
    models = {b"primary": deposit("6DNH"), b"control": deposit("8E3I")}
    monkeypatch.setattr(example, "read_cif", models.__getitem__)
    monkeypatch.setattr(example, "EXCERPT", example.digest("synthetic density evidence"))
    monkeypatch.setattr(example, "DIGESTS", {})
    monkeypatch.setattr(example, "HEADERS", {})

    def put(name, content, *, version="2026_04"):
        data = content.encode("utf-8")
        (folder / name).write_bytes(data)
        (folder / name).chmod(0o600)
        example.DIGESTS[name] = hashlib.sha256(data).hexdigest()
        if name in {"Q10570.json", "Q9C0J8.json", "O95639.json", example.ISOFORM}:
            line = f"x-uniprot-release: {version}\r\n".encode()
            header = b"HTTP/2 200\r\netag: " + name.encode() + b"\r\n" + line
            path = folder / (name + ".headers")
            path.write_bytes(header)
            path.chmod(0o600)
            example.HEADERS[name] = (
                hashlib.sha256(header).hexdigest(), hashlib.sha256(line + data).hexdigest(),
            )

    put(example.PDB, "primary")
    put(example.CONTROL, "control")
    put(example.ARTICLE, article(example.PMID, example.DOI, example.TITLE,
                                 "AAUAAA directly by both CPSF-30 and WDR33. "
                                 "CPSF-160 functions as an essential scaffold"))
    put(example.OTHER, article("36130077", "10.1261/rna.079322.122",
                               "Molecular basis for the recognition of the AUUAAA "
                               "polyadenylation signal by mPSF.",
                               "in complex with the AUUAAA PAS"))
    result_text = "synthetic full-length CPSF30"
    method_text = "synthetic isoform 2 missing 191–215"
    monkeypatch.setattr(example, "CONSTRUCT_EXCERPT", example.digest(result_text))
    monkeypatch.setattr(example, "ISOFORM_EXCERPT", example.digest(method_text))
    put(example.ASSAY, json.dumps({
        "pmcid": "PMC5816196", "pmid": example.PMID, "doi": example.DOI,
        "representation": "Selected text from the indexed PMC article",
        "results_location": "Results, Structure Determination", "results_excerpt": result_text,
        "methods_location": "Methods, Protein Expression and Purification", "methods_excerpt": method_text,
    }))
    put(example.RESULTS, json.dumps({
        "pmcid": "PMC5816196", "pmid": example.PMID, "doi": example.DOI,
        "location": "Results, paragraph citing Fig. 4A",
        "representation": "Selected clause from the rendered PMC article",
        "excerpt": "synthetic density evidence",
    }))
    put(example.ISOFORM, ">sp|O95639-2|CPSF4_HUMAN\n" + "V" * 244)
    for identifier in ("O95639", "Q10570", "Q9C0J8"):
        put(identifier + ".json", json.dumps(entry(identifier)))
    return folder, models, put


def prepare_complex(root, monkeypatch):
    folder, _, _ = prepare(root, monkeypatch)
    result = example.run(folder, apply=True)
    monkeypatch.setattr(series, "AAUAAA_SHA256", hashlib.sha256(series.encoded(result)).hexdigest())
    return folder, result


@pytest.fixture
def study(tmp_path, monkeypatch):
    return prepare(tmp_path.resolve(), monkeypatch)


def test_coverage_roles_and_private_replay(study):
    folder, _, _ = study
    result = example.run(folder)
    saved = folder / "assessment.json"
    assert not saved.exists()
    assert result["format_version"] == 3
    data = result["example"]
    assert data["rna"]["synthetic"] is True and data["rna"]["taxon"] is None
    assert data["rna"]["deposited_source"] == {"entity": "4", "label_span": [1, 17],
                                               "taxon": "NCBITaxon:10633"}
    assert data["rna"]["label_span"] == [1, 17] and data["rna"]["transcript"] is None
    assert data["rna"]["author_span"] == [-6, 10]
    assert data["rna"]["motif_span"] == [8, 13]
    assert data["rna"]["reported_density"]["weak"] == [14, 14]
    assert data["assembly"]["polymers"]["D"] == {
        "author": "E", "with_unobserved_atoms": None, "modeled": [[8, 14]], "missing": [[1, 7], [15, 17]],
    }
    a, b, c = data["partners"]
    assert [p["gene"] for p in (a, b, c)] == ["CPSF1", "WDR33", "CPSF4"]
    assert a["role"] == "scaffold" and b["role"] == c["role"] == "direct recognition"
    assert b["alignment"]["label_span"] == [16, 587] and b["alignment"]["reference_span"] == [1, 572]
    assert c["alignment"]["reference_isoform"] == c["assayed_isoform"] == "O95639-2"
    assert c["chain"] == "C" and c["isoform_evidence"] == {
        "source": "PMC5816196", "file": "PMC5816196.isoform.json",
        "results": "Results, Structure Determination",
        "methods": "Methods, Protein Expression and Purification",
        "absent_parent_span": [191, 215],
    }
    evidence = (folder / example.ASSAY).read_bytes()
    assert data["source_sha256"][example.ASSAY] == hashlib.sha256(evidence).hexdigest()
    assert all(p["assayed_isoform"] is None and "isoform_evidence" not in p for p in (a, b))
    assert c["alignment"]["reference_length"] == 244 and c["protein_reference"]["length"] == 269
    assert c["alignment"]["reference_sha256"] == example.digest("V" * 244)
    assert c["protein_reference"]["sequence_sha256"] != c["alignment"]["reference_sha256"]
    assert result["control"]["bound"] is True and result["control"]["exact_aauaaa_match"] is False
    assert example.run(folder, apply=True) == result
    assert saved.read_bytes() == series.encoded(result) and saved.stat().st_mode & 0o777 == 0o600
    before = saved.stat()
    example.run(folder, apply=True)
    assert (before.st_ino, before.st_mtime_ns) == (saved.stat().st_ino, saved.stat().st_mtime_ns)


@pytest.mark.parametrize(("column", "index", "wrong"), [
    ("entity.src_method", 3, "man"), ("pdbx_entity_src_syn.entity_id", 0, "1"),
    ("struct_ref_seq.pdbx_auth_seq_align_beg", 3, "1"), ("struct_ref_seq.pdbx_auth_seq_align_end", 3, "17"),
    ("pdbx_entity_src_syn.pdbx_end_seq_num", 0, "16"),
    ("pdbx_entity_src_syn.ncbi_taxonomy_id", 0, "9606"),
    ("exptl.method", 0, "X-RAY DIFFRACTION"), ("em_3d_reconstruction.resolution", 0, "3.5"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,B,C,D"), ("pdbx_struct_oper_list.id", 0, "2"),
    ("atom_site.label_asym_id", -1, "F"), ("atom_site.pdbx_PDB_model_num", 0, "2"),
    ("atom_site.Cartn_z", 0, "nan"), ("atom_site.occupancy", 0, "0"),
    ("atom_site.occupancy", 0, "0.5"), ("struct_ref_seq.seq_align_beg", 1, "15"),
    ("atom_site.auth_seq_id", -4, "9"), ("atom_site.label_comp_id", 0, "ARG"),
    ("struct_ref_seq_dif.details", 0, "substitution"), ("struct_ref_seq_dif.seq_num", 0, "16"),
    ("struct_ref.pdbx_db_isoform", 2, "?"), ("pdbx_audit_revision_history.minor_revision", 0, "3"),
    ("pdbx_unobs_or_zero_occ_residues.label_seq_id", 0, "2"),
])
def test_archive_disagreement(study, column, index, wrong):
    folder, models, _ = study
    models[b"primary"]["_" + column][index] = wrong
    with pytest.raises(ValueError):
        example.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


def test_rna_author_metadata_follows_the_checked_layout(study, monkeypatch):
    folder, models, _ = study
    cif = models[b"primary"]
    pmid, polymers = example.CANDIDATES["6DNH"]
    rna = polymers[-1]._replace(authors="F", db_first=1)
    monkeypatch.setitem(example.CANDIDATES, "6DNH", (pmid, [*polymers[:-1], rna]))
    cif["_entity_poly.pdbx_strand_id"][3] = "F"
    cif["_struct_ref_seq.pdbx_strand_id"][3] = "F"
    for prefix in ("db_align", "pdbx_auth_seq_align"):
        cif[f"_struct_ref_seq.{prefix}_beg"][3] = "1"
        cif[f"_struct_ref_seq.{prefix}_end"][3] = "17"
    for table in ("atom_site", "pdbx_unobs_or_zero_occ_residues"):
        for i, label in enumerate(cif[f"_{table}.label_asym_id"]):
            if label == "D":
                cif[f"_{table}.auth_asym_id"][i] = "F"
                cif[f"_{table}.auth_seq_id"][i] = cif[f"_{table}.label_seq_id"][i]
    data = example.run(folder)["example"]
    assert data["rna"]["author_chain"] == data["assembly"]["polymers"]["D"]["author"] == "F"
    assert data["rna"]["author_span"] == [1, 17]


def test_swapped_alignment_ids(study):
    folder, models, _ = study
    models[b"primary"]["_struct_ref_seq.align_id"][1:3] = ["3", "2"]
    with pytest.raises(ValueError, match="struct_ref_seq"):
        example.run(folder)


@pytest.mark.parametrize("column", ["_struct_ref_seq.align_id", "_pdbx_entity_src_syn.entity_id"])
def test_missing_alignment_or_source(study, column):
    folder, models, _ = study
    del models[b"primary"][column]
    with pytest.raises(KeyError, match=column):
        example.run(folder)


def test_new_atom_exception_requires_review(study):
    folder, models, _ = study
    models[b"primary"]["_pdbx_unobs_or_zero_occ_atoms.label_seq_id"] = ["14"]
    with pytest.raises(ValueError, match="atom exception"):
        example.run(folder)


def test_missing_following_nucleotide(study):
    folder, models, _ = study
    for key, column in models[b"primary"].items():
        if key.startswith("_atom_site."):
            del column[-4]
    with pytest.raises(ValueError, match="RNA coordinates"):
        example.run(folder)


@pytest.mark.parametrize(("key", "index", "before", "after"), [
    (b"control", 2, "AUUAAA", "AAUAAA"), (b"primary", 3, "AAUAAA", "AUUAAA"),
    (b"primary", 1, "LL", "LK"), (b"primary", 2, "VV", "VK"),
])
def test_wrong_variant_or_segment(study, key, index, before, after):
    folder, models, _ = study
    for field in ("pdbx_seq_one_letter_code", "pdbx_seq_one_letter_code_can"):
        values = models[key]["_entity_poly." + field]
        values[index] = values[index].replace(before, after, 1)
    with pytest.raises(ValueError, match="motif|selected reference"):
        example.run(folder)


@pytest.mark.parametrize(("name", "before", "after"), [
    (example.ARTICLE, "essential scaffold", "recognizer"), (example.OTHER, "AUUAAA PAS", "AAUAAA PAS"),
    (example.RESULTS, "4A", "4B"), (example.RESULTS, "synthetic", "new"),
    (example.ISOFORM, "O95639-2", "O95639-1"), (example.ISOFORM, "VV", "LV"),
    ("O95639.json", "30 kDa", "160 kDa"), ("Q10570.json", "CPSF1_HUMAN", "CPSF4_HUMAN"),
    ("Q9C0J8.json", '"WDR33"', '"CPSF1"'), ("Q10570.json", "subunit 1", "subunit 4"),
    ("O95639.json", "191", "190"), ("O95639.json", "C=1-269", "C=1-244"),
    ("O95639.json", "VSP_008601", "VSP_008602"), ("Q10570.json", "209", "210"),
    ("Q9C0J8.json", "Displayed", "Described"), ("Q9C0J8.json", "Q9C0J8", "Q10570"),
])
def test_repinning_invalid_evidence_does_not_validate_it(study, name, before, after):
    folder, _, put = study
    original = (folder / name).read_text()
    assert before in original
    put(name, original.replace(before, after, 1))
    with pytest.raises(ValueError):
        example.run(folder)


@pytest.mark.parametrize(("field", "changed", "reason"), [
    ("pmcid", "PMC9745836", "source and locations"),
    ("pmid", "36130077", "source and locations"),
    ("doi", "10.1261/rna.079322.122", "source and locations"),
    ("results_location", "Results, Figure 4A", "source and locations"),
    ("methods_location", "Methods, another experiment", "source and locations"),
    ("results_excerpt", "synthetic CPSF30 fragment", "full-length CPSF30"),
    ("methods_excerpt", "synthetic isoform 1 missing 191–215", "isoform in 6DNH Methods"),
    ("methods_excerpt", "synthetic isoform 2 missing 191–216", "isoform in 6DNH Methods"),
    ("methods_excerpt", None, "isoform in 6DNH Methods"),
])
def test_assay_requires_both_6dnh_passages_after_refresh(study, field, changed, reason):
    folder, _, put = study
    record = json.loads((folder / example.ASSAY).read_bytes())
    if changed is None:
        del record[field]
    else:
        assert record[field] != changed
        record[field] = changed
    put(example.ASSAY, json.dumps(record))
    with pytest.raises(ValueError, match=reason):
        example.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


@pytest.mark.parametrize("document", ["[]", "null", "1", '"text"'])
def test_assay_requires_a_json_object(study, document):
    folder, _, put = study
    put(example.ASSAY, document)
    with pytest.raises(ValueError, match="assay source and locations"):
        example.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


@pytest.mark.parametrize("fault", ["missing", "duplicate", "substitution"])
def test_assay_requires_the_reviewed_partners(study, fault):
    folder, _, _ = study
    result = example.run(folder)
    partners = result["example"]["partners"]
    if fault == "missing":
        partners.pop()
    elif fault == "duplicate":
        partners.append(partners[2])
    else:
        partners[2]["protein_reference"]["accession"] = "UniProtKB:Q14671"
        partners[2]["assayed_isoform"] = None
        del partners[2]["isoform_evidence"]
    with pytest.raises(ValueError, match="partner identities"):
        series.check_6dnh_assay(result)


def test_old_receipt_is_never_overwritten(study):
    folder, _, _ = study
    path = folder / "assessment.json"
    previous = series.encoded({"format_version": 2})
    path.write_bytes(previous)
    path.chmod(0o600)
    before = path.stat()
    assert example.run(folder)["format_version"] == 3
    with pytest.raises(ValueError, match="conflicting observation"):
        example.run(folder, apply=True)
    assert path.read_bytes() == previous
    assert (path.stat().st_ino, path.stat().st_mtime_ns) == (before.st_ino, before.st_mtime_ns)


def test_alternative_release(study):
    folder, _, put = study
    name = example.ISOFORM
    put(name, (folder / name).read_text(), version="2026_03")
    with pytest.raises(ValueError, match="release"):
        example.run(folder)


def test_swapped_header_same_release(study):
    folder, _, _ = study
    name = example.ISOFORM
    (folder / (name + ".headers")).write_bytes((folder / "Q10570.json.headers").read_bytes())
    with pytest.raises(ValueError, match="header"):
        example.run(folder)


def test_body_release_binding(study):
    folder, _, _ = study
    name = example.ISOFORM
    body = (folder / name).read_bytes() + b"\n"
    (folder / name).write_bytes(body)
    example.DIGESTS[name] = hashlib.sha256(body).hexdigest()
    with pytest.raises(ValueError, match="release header and response"):
        example.run(folder)


def test_series_uses_the_digest_frozen_in_the_assessment(tmp_path, monkeypatch):
    folder, result = prepare_complex(tmp_path.resolve(), monkeypatch)
    name = "Q10570.json"
    changed = (folder / name).read_bytes() + b"\n"
    (folder / name).write_bytes(changed)
    example.DIGESTS[name] = hashlib.sha256(changed).hexdigest()
    monkeypatch.setattr(example, "run", lambda folder, *, apply: result)
    with pytest.raises(ValueError, match="SHA-256 of Q10570"):
        series.check_complex(folder, {})


@pytest.mark.parametrize("fault", ["different", "role", "coverage", "control",
                                   "overlap", "study", "tag"])
def test_series_rejects_drift_even_if_both_reports_agree(tmp_path, monkeypatch, fault):
    folder, result = prepare_complex(tmp_path.resolve(), monkeypatch)
    example_data = result["example"]
    a, b, _ = example_data["partners"]
    prior = {}
    if fault == "role":
        a["role"] = b["role"]
    elif fault == "coverage":
        example_data["assembly"]["polymers"]["D"]["modeled"] = [[1, 17]]
    elif fault == "control":
        result["control"]["bound"] = False
    elif fault == "tag":
        b["alignment"]["expression_tag"] = [1, 14]
    elif fault == "overlap":
        prior["other"] = ("1", "other", "other", "UniProtKB:Q10570")
    elif fault == "study":
        prior["other"] = ("1", "other", "6DNH", "other")
    saved = folder / "assessment.json"
    saved.write_bytes(b"{}" if fault == "different" else series.encoded(result))
    monkeypatch.setattr(example, "run", lambda folder, *, apply: result)
    diagnostic = {
        "different": "Saved assessment differs", "overlap": "partner identities", "study": "Repeated study",
    }.get(fault, "reviewed 6DNH assessment")
    with pytest.raises(ValueError, match=diagnostic):
        series.check_complex(folder, prior)


@pytest.mark.parametrize(("fault", "diagnostic"), [
    (0, "full reference metadata"), (1, "full reference metadata"), (2, "full reference metadata"),
    ("doi", "Repeated study"), ("prior_doi", "Repeated study"), ("both_dois", "Repeated study"),
    ("pmid", "Repeated study"),
    ("duplicate", "partner identities"), ("native", "unresolved RNA"), ("assayed", "earlier assayed isoform"),
    ("other_assay", "unresolved 6DNH partner"), ("wrong_source", "earlier assayed isoform"),
    ("missing_evidence", "earlier assayed isoform"), ("interval", "earlier assayed isoform"),
    ("reference", "earlier assayed isoform"), ("version", "assay version"), ("digest", "assay version"),
    ("fasta_manifest", "FASTA pin"), ("missing_fasta_pin", "FASTA pin"),
    ("fasta_bytes", "SHA-256 of O95639-2"), ("parent_hash", "isoform sequence digest"),
    ("null_hash", "isoform sequence digest"), ("missing_hash", "isoform sequence digest"),
    ("segment_only", "isoform sequence digest"), ("reference_only", "isoform sequence digest"),
    ("matched_residues", "earlier assayed isoform"), ("reference_length", "earlier assayed isoform"),
    ("unresolved_evidence", "unresolved 6DNH partner"),
])
def test_series_checks_independent_of_receipt_pin(tmp_path, monkeypatch, fault, diagnostic):
    folder, result = prepare_complex(tmp_path.resolve(), monkeypatch)
    data = result["example"]
    partners = data["partners"]
    observed = {}
    if fault in ("doi", "prior_doi", "both_dois"):
        if fault != "prior_doi":
            data["study"]["doi"] = example.DOI.upper()
        prior_doi = example.DOI if fault == "doi" else example.DOI.upper()
        observed["other"] = ("1", prior_doi, "other", "other")
    elif fault == "pmid":
        observed["other"] = (example.PMID, "other", "other", "other")
    elif fault == "duplicate":
        partners[1] = partners[0]
    elif fault == "native":
        data["rna"]["taxon"] = "NCBITaxon:10633"
    elif fault == "assayed":
        partners[2]["assayed_isoform"] = None
    elif fault == "other_assay":
        partners[1]["assayed_isoform"] = "Q9C0J8-1"
    elif fault == "wrong_source":
        partners[2]["isoform_evidence"]["source"] = "PMC9745836"
    elif fault == "missing_evidence":
        del partners[2]["isoform_evidence"]
    elif fault == "interval":
        partners[2]["isoform_evidence"]["absent_parent_span"] = [190, 214]
    elif fault == "reference":
        partners[2]["alignment"]["reference_isoform"] = "O95639-1"
    elif fault == "version":
        result["format_version"] = 2
    elif fault == "digest":
        data["source_sha256"][example.ASSAY] = "4" * 64
    elif fault == "unresolved_evidence":
        partners[0]["isoform_evidence"] = partners[2]["isoform_evidence"]
    elif fault == "fasta_manifest":
        data["source_sha256"][example.ISOFORM] = "4" * 64
    elif fault == "missing_fasta_pin":
        del data["source_sha256"][example.ISOFORM]
    elif fault == "fasta_bytes":
        path = folder / example.ISOFORM
        path.write_bytes(path.read_bytes() + b"\n")
    elif fault in ("matched_residues", "reference_length"):
        partners[2]["alignment"][fault] = 244.0
    elif fault in ("parent_hash", "null_hash", "missing_hash", "segment_only", "reference_only"):
        alignment = partners[2]["alignment"]
        replacement = partners[2]["protein_reference"]["sequence_sha256"] if fault != "null_hash" else None
        if fault != "reference_only":
            alignment["segment_sha256"] = replacement
        if fault != "segment_only":
            alignment["reference_sha256"] = replacement
        if fault == "missing_hash":
            del alignment["reference_sha256"]
    else:
        partners[fault]["protein_reference"]["length"] = 244
    # Even an updated digest and agreement of both reports cannot excuse a bad reference.
    payload = series.encoded(result)
    (folder / "assessment.json").write_bytes(payload)
    monkeypatch.setattr(example, "run", lambda folder, *, apply: result)
    monkeypatch.setattr(series, "AAUAAA_SHA256", hashlib.sha256(payload).hexdigest())
    with pytest.raises(ValueError, match=diagnostic):
        series.check_complex(folder, observed)
