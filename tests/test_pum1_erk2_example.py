"""Exercise a synthetic 3Q0N archive, primary sources and private replay for #373, 2026-12-31 UTC."""

import gzip
import hashlib
import io
import json
import xml.etree.ElementTree as ET

import pytest
from Bio.PDB import MMCIFIO

from scripts.adhoc import verify_pum1_erk2_example as checker
from scripts.adhoc.verify_pum1_example import FEATURES

# Invented polymers. Only the MET site at A/105 has alternate coordinates.
RNA = "GCAU" * 2
SEGMENT = "K" * 104 + "M" + "K" * 235 + "YM" + "Q" * 7
REFERENCE = "L" * 827 + SEGMENT + "L" * 10
DEPOSITS = ["3Q0L", "3Q0M", "3Q0N", "3Q0O", "3Q0P", "3Q0Q", "3Q0R", "3Q0S"]


@pytest.fixture
def entry():
    features = [{
        "type": kind, "description": name,
        "location": {"start": {"value": start, "modifier": "EXACT"},
                     "end": {"value": end, "modifier": "EXACT"}},
        "evidences": [{"evidenceCode": code, "source": source, "id": ident}
                      for code, source, ident in evidence],
    } for kind, name, start, end, evidence in FEATURES]
    return {
        "primaryAccession": "Q14671", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"taxonId": 9606}, "genes": [{"geneName": {"value": "PUM1"}}],
        "entryAudit": {"entryVersion": 213, "sequenceVersion": 3},
        "comments": [{"commentType": "ALTERNATIVE PRODUCTS", "isoforms": [
            {"isoformIds": ["Q14671-1"], "isoformSequenceStatus": "Displayed"},
        ]}],
        "sequence": {"length": 1186, "value": REFERENCE}, "features": features,
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "3Q0N", "properties": [
            {"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "2.40 A"},
            {"key": "Chains", "value": "A/B=828-1176"},
        ]}],
        "references": [{"referencePositions": list(checker.POSITIONS), "citation": {
            "title": checker.TITLE, "citationCrossReferences": [
                {"database": "PubMed", "id": checker.PMID}, {"database": "DOI", "id": checker.DOI},
            ],
        }}],
    }


@pytest.fixture
def article():
    links = "".join(f"<AccessionNumber>{pdb}</AccessionNumber>" for pdb in DEPOSITS)
    return f"""<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>21397187</PMID>
    <Article><ArticleTitle>{checker.TITLE}</ArticleTitle>
    <Abstract><AbstractText>Test crystal structures with PUM1, PUM2 and erk2.</AbstractText></Abstract>
    <DataBankList><DataBank><DataBankName>PDB</DataBankName>
    <AccessionNumberList>{links}</AccessionNumberList></DataBank></DataBankList></Article>
    </MedlineCitation><PubmedData><ArticleIdList><ArticleId IdType="doi">{checker.DOI}</ArticleId>
    <ArticleId IdType="pubmed">21397187</ArticleId><ArticleId IdType="pmc">PMC3063405</ArticleId>
    <ArticleId IdType="mid">NIHMS267801</ArticleId></ArticleIdList></PubmedData>
    </PubmedArticle></PubmedArticleSet>""".encode()


@pytest.fixture
def manuscript(monkeypatch):
    data = ET.fromstring(f"""<collection><source>BioC-API</source><document><id>3063405</id>
    <infon key="license">author_manuscript</infon><passage>
    <infon key="article-id_pmc">3063405</infon><infon key="article-id_pmid">21397187</infon>
    <infon key="article-id_doi">{checker.DOI}</infon><infon key="article-id_manuscript">NIHMS267801</infon>
    <infon key="type">front</infon><text>{checker.TITLE.rstrip('.')}</text></passage>
    <passage><infon key="section_type">METHODS</infon><infon key="type">paragraph</infon>
    <text>Diffraction data were collected for synthetic tests.</text></passage>
    <passage><infon key="section_type">METHODS</infon><infon key="type">paragraph</infon>
    <text>The structures of PUM1-HD:RNA and PUM2-HD:RNA complexes were determined by molecular replacement
    with test coordinates (PDB ID: 1M8Y) as a search model.</text>
    </passage><passage><infon key="section_type">TABLE</infon><infon key="type">table_caption</infon>
    <infon key="id">T1</infon><text>Test caption</text></passage>
    <passage><infon key="section_type">TABLE</infon><infon key="type">table</infon>
    <infon key="id">T1</infon><text>Test refinement</text></passage>
    <passage><infon key="section_type">TABLE</infon><infon key="type">table_footnote</infon>
    <infon key="id">T1</infon><text>Test note</text></passage></document></collection>""")
    # Pin the unmodified synthetic statement before any negative-control edits.
    model_text = data.findall("document/passage[infon='METHODS']/text")[1].text
    sentence = " ".join(model_text.split()).partition(".")[0]
    monkeypatch.setattr(checker, "MODEL_SENTENCE_SHA256", hashlib.sha256(sentence.encode()).hexdigest())
    heads = ["p38αNREa", "p38αNREb", "erk2NRE", "erk2NRE", "hbNRE1", "p38αNREa", "p38αNREb", "erk2NRE"]
    limits = ["50-2.5", "50-2.7", "50-2.4", "50-2.8", "50-2.6", "50-2.0", "50-2.0", "50-2.0"]
    table = ET.fromstring("""<table><thead><tr><th colspan="1"/><th colspan="5">PUM1-HD</th>
    <th colspan="3">PUM2-HD</th></tr></thead><tbody/></table>""")
    for section, tag, label, values in (("thead", "th", "RNA", heads), ("tbody", "td", "PDB ID", DEPOSITS),
                                        ("tbody", "td", "Resolution, Å", limits)):
        row = ET.SubElement(table.find(section), "tr")
        for cell in [label, *values]:
            ET.SubElement(row, tag, colspan="1").text = cell
    passage = data.find("document/passage[infon='table']")
    ET.SubElement(passage, "infon", key="xml").text = ET.tostring(table, encoding="unicode")
    return ET.tostring(data, encoding="utf-8")


@pytest.fixture
def cif(monkeypatch):
    """Minimal residues and a complete set of alternate atoms at A/105."""
    monkeypatch.setattr(checker, "RNA_SHA256", hashlib.sha256(RNA.encode()).hexdigest())
    data = {}

    def add(category, fields, *values):
        for field, value in zip(fields.split(), values, strict=True):
            data.setdefault(f"_{category}.{field}", []).append(str(value))

    add("entry", "id", "3Q0N")
    add("exptl", "method", "X-RAY DIFFRACTION")
    add("refine", "ls_d_res_high pdbx_method_to_determine_struct pdbx_starting_model ls_number_reflns_obs",
        "2.4", "MOLECULAR REPLACEMENT", "?", 31306)
    add("reflns", "d_resolution_high number_obs", "2.4", 31306)
    add("diffrn_detector", "pdbx_collection_date", "2008-07-05")
    add("symmetry", "space_group_name_H-M", "C 1 2 1")
    add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        "Structure model", 1, 3, "2024-02-21")
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
        "primary", checker.PMID, checker.DOI, checker.TITLE)
    for row in ("1 polymer man", "2 polymer syn", "3 water nat"):
        add("entity", "id type src_method", *row.split())
    add("entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", 1, 9606)
    add("pdbx_entity_src_syn", "entity_id ncbi_taxonomy_id organism_scientific", 2, "?", "?")
    for row in ((1, "UNP", "Q14671", 1, "?", 828, SEGMENT),
                (2, "PDB", "3Q0N", 2, "?", "?", RNA)):
        add("struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform "
            "pdbx_align_begin pdbx_seq_one_letter_code", *row)

    add("pdbx_struct_oper_list", "id type", 1, "identity operation")
    for i, group in enumerate(("A,C,E,G", "B,D,F,H"), 1):
        add("pdbx_struct_assembly", "id details method_details oligomeric_count",
            i, "author_and_software_defined_assembly", "PISA", 2)
        add("pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list", i, 1, group)
    fields = ("pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id label_seq_id auth_seq_id "
              "pdbx_PDB_ins_code label_comp_id auth_comp_id label_atom_id auth_atom_id occupancy "
              "group_PDB label_alt_id Cartn_x Cartn_y Cartn_z")
    add("pdbx_entity_nonpoly", "entity_id comp_id", 3, "HOH")
    for chain in "EFGH":
        add("struct_asym", "id entity_id", chain, 3)
        add("atom_site", fields, 1, 3, chain, "A", ".", 200, "?", "HOH", "HOH", "O", "O", 1,
            "HETATM", ".", 1, 2, 3)

    flags = ("PDB_model_num polymer_flag occupancy_flag auth_asym_id auth_comp_id auth_seq_id "
             "PDB_ins_code label_asym_id label_comp_id label_seq_id")
    amino = {"K": "LYS", "Y": "TYR", "M": "MET", "Q": "GLN"}
    for entity, kind, chains, sequence, offset, first, accession in (
        (1, "polypeptide(L)", "AB", SEGMENT, 827, 1, "Q14671"),
        (2, "polyribonucleotide", "CD", RNA, 0, 3, "3Q0N"),
    ):
        end = len(sequence)
        add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can pdbx_target_identifier",
            entity, kind, ",".join(chains), sequence, sequence, "?")
        names = [amino[aa] for aa in sequence] if entity == 1 else list(sequence)
        for pos, mon in enumerate(names, 1):
            add("entity_poly_seq", "entity_id num mon_id", entity, pos, mon)
        for i, chain in enumerate(chains, first):
            add("struct_asym", "id entity_id", chain, entity)
            add("struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
                "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
                "pdbx_auth_seq_align_end", i, entity, "3Q0N", chain, 1, end, accession,
                1 + offset, end + offset, 1 + offset, end + offset)
            for pos, mon in enumerate(names, 1):
                number = pos + offset
                missing = pos > {"A": 341, "B": 340, "C": 8, "D": 7}[chain]
                auth = ("?", "?", "?") if missing else (number, mon, mon)
                add("pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                    "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code",
                    chain, entity, pos, mon, number, *auth, chain, ".")
                residue = (chain, mon, number, "?", chain, mon, pos)
                if missing:
                    add("pdbx_unobs_or_zero_occ_residues", flags, 1, "Y", 1, *residue)
                    continue
                if chain == "A" and pos == 105:
                    for atom in ("CA", "CB", "CG", "SD", "CE"):
                        for alt, value, x in (("A", "0.44", 2), ("B", "0.56", 3)):
                            add("atom_site", fields, 1, entity, chain, chain, pos, number, "?", mon, mon,
                                atom, atom, value, "ATOM", alt, x, 2, -1)
                    continue
                atom = "CA" if entity == 1 else "P"
                add("atom_site", fields, 1, entity, chain, chain, pos, number, "?", mon, mon,
                    atom, atom, 1, "ATOM", ".", 1, 2, -1)
                if chain == "A" and pos == 20:
                    add("pdbx_unobs_or_zero_occ_atoms", flags + " auth_atom_id label_atom_id",
                        1, "Y", 1, *residue, "CB", "CB")
    return data


@pytest.fixture
def workspace(tmp_path, monkeypatch, entry, article, manuscript, cif):
    path = tmp_path.resolve() / "private"
    path.mkdir(mode=0o700)
    writer, stream = MMCIFIO(), io.StringIO()
    writer.set_dict({"data_": "3Q0N", **cif})
    writer.save(stream)
    body = json.dumps(entry).encode()
    release = b"x-uniprot-release: test_release\r\n"
    header = b"HTTP/2 200\r\n" + release + b"\r\n"
    inputs = {checker.PDB: gzip.compress(stream.getvalue().encode()), checker.UNIPROT: body,
              checker.ARTICLE: article, checker.MANUSCRIPT: manuscript, checker.HEADER: header}
    for name, data in inputs.items():
        (path / name).write_bytes(data)
        (path / name).chmod(0o600)
        if name in checker.DIGESTS:
            monkeypatch.setitem(checker.DIGESTS, name, hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(checker, "HEADER_SHA256", hashlib.sha256(header).hexdigest())
    monkeypatch.setattr(checker, "RELEASE_AND_BODY", hashlib.sha256(release + body).hexdigest())
    return path


def test_sixth_study_preview_and_save(workspace):
    preview = checker.run(workspace)
    path = workspace / "assessment.json"
    assert not path.exists()
    ex = preview["example"]
    assert ex["study"]["pmid"] == "21397187"
    assert ex["study"]["pdb"] == "3Q0N"
    assert ex["study"]["search_model_pdb"] == "1M8Y"
    assert ex["study"]["search_model_source"] == "PMC3063405"
    assert ex["study"]["related_deposits"] == DEPOSITS
    assert ex["study"]["collection_date"] == "2008-07-05"
    assert ex["study"]["space_group"] == "C 1 2 1"
    assert ex["source_sha256"] == {
        name: hashlib.sha256((workspace / name).read_bytes()).hexdigest()
        for name in (checker.ARTICLE, checker.MANUSCRIPT, checker.PDB, checker.UNIPROT, checker.HEADER)
    }
    assert ex["protein_reference"]["accession"] == "UniProtKB:Q14671"
    assert len(ex["protein_reference"]["features"]) == 9
    assert ex["assayed_protein"]["entity"] == "1" and ex["rna"]["entity"] == "2"
    assert ex["assayed_protein"]["reference_span"] == [828, 1176]
    assert ex["assayed_protein"]["segment_sha256"] == hashlib.sha256(SEGMENT.encode()).hexdigest()
    assert ex["assayed_protein"]["alternate_sites"] == [
        {"label_chain": "A", "label_position": 105, "atom": atom, "occupancies": {"A": "0.44", "B": "0.56"}}
        for atom in ("CA", "CB", "CG", "SD", "CE")
    ]
    assert ex["assayed_protein"]["matched_residues"] == 349
    assert ex["assayed_protein"]["assayed_isoform"] is None
    assert ex["rna"]["transcript"] is ex["rna"]["taxon"] is None
    assert ex["rna"]["label_span"] == ex["rna"]["author_span"] == [1, 8]
    assert ex["rna"]["sequence_sha256"] == hashlib.sha256(RNA.encode()).hexdigest()
    first, second = ex["assemblies"]
    for item, chains, last in ((first, "AC", 341), (second, "BD", 340)):
        for role, chain in zip(("protein", "rna"), chains, strict=True):
            assert item[role]["label_chain"] == item[role]["author_chain"] == chain
        assert item["protein"]["with_coordinates"] == [[1, last]]
        assert item["protein"]["missing"] == [[last + 1, 349]]
    assert first["rna"]["with_coordinates"] == [[1, 8]]
    assert second["rna"]["with_coordinates"] == [[1, 7]]
    assert second["rna"]["missing"] == [[8, 8]]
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


@pytest.mark.parametrize(("field", "index", "wrong"), [
    ("entry.id", 0, "3Q0O"), ("citation.pdbx_database_id_PubMed", 0, "12202039"),
    ("pdbx_audit_revision_history.minor_revision", 0, "2"), ("entity.src_method", 1, "man"),
    ("entity_poly.type", 1, "polypeptide(L)"), ("entity_src_gen.entity_id", 0, "2"),
    ("pdbx_entity_src_syn.ncbi_taxonomy_id", 0, "9606"), ("struct_asym.entity_id", -1, "1"),
    ("diffrn_detector.pdbx_collection_date", 0, "2001-03-07"),
    ("symmetry.space_group_name_H-M", 0, "P 21 21 21"), ("refine.ls_d_res_high", 0, "2.8"),
    ("refine.pdbx_starting_model", 0, "1M8Y"), ("refine.pdbx_method_to_determine_struct", 0, "?"),
    ("reflns.number_obs", 0, "31307"), ("refine.ls_number_reflns_obs", 0, "31307"),
    ("struct_ref.pdbx_seq_one_letter_code", 0, REFERENCE[827:]),
    ("struct_ref.pdbx_seq_one_letter_code", 1, RNA[:-1]),
    ("struct_ref_seq.db_align_end", 1, "1175"), ("struct_ref_seq.seq_align_end", -1, "7"),
    ("pdbx_poly_seq_scheme.auth_seq_num", -1, "8"), ("atom_site.auth_seq_id", -1, "17"),
    ("pdbx_unobs_or_zero_occ_residues.label_seq_id", -1, "7"),
    ("pdbx_unobs_or_zero_occ_residues.label_asym_id", -1, "C"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,D,E,G"),
    ("pdbx_struct_assembly.details", 0, "author_defined_assembly"),
    ("pdbx_struct_assembly.method_details", 1, "?"),
])
def test_inconsistent_deposit(cif, field, index, wrong):
    column = cif["_" + field]
    assert column[index] != wrong
    column[index] = wrong
    with pytest.raises(ValueError):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE))


def test_alternate_site_requires_met_even_if_reference_agrees(cif):
    altered = SEGMENT[:104] + "K" + SEGMENT[105:]
    for key in ("_entity_poly.pdbx_seq_one_letter_code", "_entity_poly.pdbx_seq_one_letter_code_can",
                "_struct_ref.pdbx_seq_one_letter_code"):
        cif[key][0] = altered
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE[:827] + altered + REFERENCE[1176:])


def test_unmodeled_base_is_still_part_of_the_assayed_rna(cif):
    # Both sequence fields and the reference change together, leaving D's modeled span intact.
    altered = RNA[:-1] + "A"
    for key in ("_entity_poly.pdbx_seq_one_letter_code", "_entity_poly.pdbx_seq_one_letter_code_can",
                "_struct_ref.pdbx_seq_one_letter_code"):
        cif[key][1] = altered
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE)


@pytest.mark.parametrize("change", ["omitted", "duplicate", "occupancy", "chain", "dot", "renamed"])
def test_exact_alternate_sites(cif, change):
    site = {k.removeprefix("_atom_site."): v for k, v in cif.items() if k.startswith("_atom_site.")}
    idx = site["label_alt_id"].index("B")
    if change == "omitted":
        for column in site.values():
            column.pop(idx)
    elif change in {"duplicate", "dot"}:
        for column in site.values():
            column.append(column[idx])
        if change == "dot":
            site["label_alt_id"][-1] = "."
            site["occupancy"][-1] = "1"
    elif change == "occupancy":
        site["occupancy"][idx] = "0.44"
    elif change == "chain":
        site["label_asym_id"][idx] = site["auth_asym_id"][idx] = "B"
    else:
        site["label_atom_id"][idx] = site["auth_atom_id"][idx] = "XX"
    with pytest.raises(ValueError):
        checker.crystal(cif, RNA, SEGMENT)


@pytest.mark.parametrize("change", ["related", "wrong_span", "wrong_study", "positions"])
def test_uniprot_link_and_experiment_required(entry, change):
    assert checker.reference(entry) == REFERENCE
    link = entry["uniProtKBCrossReferences"][0]
    ref = entry["references"][0]
    if change == "related":
        link["id"] = "3Q0O"
    elif change == "wrong_span":
        link["properties"][-1]["value"] = "A/B=828-1175"
    elif change == "wrong_study":
        ref["citation"]["citationCrossReferences"][0]["id"] = "12202039"
    else:
        ref["referencePositions"] = ["DOMAIN"]
    with pytest.raises(ValueError):
        checker.reference(entry)


@pytest.mark.parametrize("target", [b"21397187", b"PMC3063405", b"3Q0N", b"erk2"])
def test_pubmed_source_and_deposit_group(article, target):
    checker.check_article(article)
    assert target in article
    with pytest.raises(ValueError):
        checker.check_article(article.replace(target, b"other"))


@pytest.mark.parametrize(("old", "bad"), [
    (b"21397187", b"12202039"), (b"1M8Y", b"3Q0O"), (b"3Q0N", b"3Q0O"),
    (b"50-2.4", b"50-2.8"), (b"PUM1-HD", b"PUM2-HD"), (b"erk2NRE", b"other"),
    (b"Diffraction data were collected", b"unknown"), (b"METHODS", b"INTRO"),
    (b'colspan="5"', b'colspan="4"'),
])
def test_manuscript_proves_pair_and_model_dependency(manuscript, old, bad):
    checker.check_manuscript(manuscript)
    assert old in manuscript
    with pytest.raises(ValueError):
        checker.check_manuscript(manuscript.replace(old, bad, 1))


@pytest.mark.parametrize(("path", "tag", "position"), [
    ("thead/tr[1]", "td", 1), ("thead/tr[2]", "td", 3),
    ("tbody/tr[1]", "th", 3), ("tbody/tr[2]", "th", 3),
])
def test_mixed_cells_cannot_shift_columns(manuscript, path, tag, position):
    root = ET.fromstring(manuscript)
    payload = root.find("document/passage[infon='table']/infon[@key='xml']")
    table = ET.fromstring(payload.text)
    extra = ET.Element(tag)
    extra.text = "shift"
    table.find(path).insert(position, extra)
    payload.text = ET.tostring(table, encoding="unicode")
    with pytest.raises(ValueError, match="Table 1"):
        checker.check_manuscript(ET.tostring(root))


@pytest.mark.parametrize("replacement", [
    b"PUM2-HD:RNA", b"PUM1-HD:RNA was analyzed separately. Only PUM2-HD:RNA",
])
def test_search_model_must_cover_pum1(manuscript, replacement):
    checker.check_manuscript(manuscript)
    subject = b"PUM1-HD:RNA and PUM2-HD:RNA"
    assert manuscript.count(subject) == 1
    with pytest.raises(ValueError, match="model"):
        checker.check_manuscript(manuscript.replace(subject, replacement))


def test_pum2_only_qualification_in_the_same_sentence(manuscript):
    checker.check_manuscript(manuscript)
    assert manuscript.count(b"with test coordinates") == 1
    excluded = manuscript.replace(b"with test coordinates",
                                  b"with another model for PUM1 and only for PUM2 with test coordinates")
    with pytest.raises(ValueError, match="model"):
        checker.check_manuscript(excluded)


@pytest.mark.parametrize("duplicate", ["body", "xml"])
def test_duplicate_table_data_is_ambiguous(manuscript, duplicate):
    checker.check_manuscript(manuscript)
    root = ET.fromstring(manuscript)
    table = root.find("document/passage[infon='table']")
    if duplicate == "body":
        root.find("document").append(table)
    else:
        table.append(table.find("infon[@key='xml']"))
    with pytest.raises(ValueError):
        checker.check_manuscript(ET.tostring(root))


@pytest.mark.parametrize("name", [checker.MANUSCRIPT, checker.ARTICLE, checker.PDB])
def test_wrong_source_cannot_save_assessment(workspace, name):
    (workspace / name).write_bytes(b"wrong source")
    with pytest.raises(ValueError):
        checker.run(workspace, apply=True)
    assert not (workspace / "assessment.json").exists()
