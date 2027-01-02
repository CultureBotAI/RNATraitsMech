"""Test one paired crystal study with invented inputs for #469, 2027-01-02 UTC."""

import hashlib
import json

import pytest

from scripts.adhoc import verify_cfim25_example as cf
from scripts.adhoc import verify_partner_series as series
from scripts.adhoc.partner_crystal import EXCEPTION_FIELDS

PROTEIN = "L" * 227
RNAS = {"3MDI": "UGUACC", "3MDG": "CUGUAC"}
PARAGRAPH = "Invented asymmetric unit and A6"
CAPTION = "Synthetic caption"


def reference():
    name = "Cleavage and polyadenylation specificity factor subunit 5"

    def feature(kind, text, start, end, **kw):
        return {"type": kind, "description": text, **kw, "location": {
            "start": {"modifier": "EXACT", "value": start}, "end": {"modifier": "EXACT", "value": end},
        }}

    return {
        "primaryAccession": "O43809", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "uniProtkbId": "CPSF5_HUMAN", "organism": {"taxonId": 9606},
        "genes": [{"geneName": {"value": "NUDT21"}}],
        "proteinDescription": {"recommendedName": {"fullName": {"value": name}}},
        "entryAudit": {"entryVersion": 213, "sequenceVersion": 1},
        "sequence": {"value": PROTEIN, "length": 227}, "comments": [],
        "features": [
            feature("Chain", name, 2, 227, featureId="PRO_0000057150"),
            feature("Domain", "Nudix hydrolase", 76, 201, evidences=[dict(cf.DOMAIN)]),
            feature("Sequence conflict", "in Ref. 2; CAG33200", 57, 57),
            feature("Sequence conflict", "in Ref. 3; CAD97606", 112, 112),
            feature("Sequence conflict", "in Ref. 3; CAD97606", 218, 218),
        ],
        "references": [{
            "citation": {"title": cf.TITLE, "citationCrossReferences": [
                {"database": "PubMed", "id": cf.PMID}, {"database": "DOI", "id": cf.DOI},
            ]},
            "referencePositions": [
                "X-RAY CRYSTALLOGRAPHY IN COMPLEXES WITH RNA UGUACC AND CUGUAC", "FUNCTION", "SUBUNIT",
                "MUTAGENESIS OF GLU-55; ARG-63; GLU-81 AND PHE-103",
            ],
        }],
        "uniProtKBCrossReferences": [{"database": "PDB", "id": pdb, "properties": [
            {"key": "Chains", "value": "A/B=1-227"}, {"key": "Method", "value": "X-ray"},
            {"key": "Resolution", "value": resolution + " A"},
        ]} for pdb, resolution in [("3MDI", "2.07"), ("3MDG", "2.22")]],
    }


def synthetic(pdb):
    cif = {}
    is_i = pdb == "3MDI"
    glycerol, water = ("DE", "FGH") if is_i else ("DEF", "GHI")

    def add(category, fields, *values):
        for field, value in zip(fields.split(), values, strict=True):
            cif.setdefault(f"_{category}.{field}", []).append(str(value))

    add("entry", "id", pdb)
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title", "primary", cf.PMID,
        cf.DOI, cf.TITLE)
    for i, date in enumerate(("2010-06-02", "2011-07-13", "2023-09-06")):
        add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
            "Structure model", 1, i, date)
    add("exptl", "method", "X-RAY DIFFRACTION")
    add("refine", "ls_d_res_high", "2.070" if is_i else "2.22")
    add("entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id pdbx_host_org_ncbi_taxonomy_id",
        1, 9606, 562)
    add("pdbx_struct_oper_list", "id type symmetry_operation", 1, "identity operation", "x,y,z")
    details = "author_and_software_defined_assembly" if is_i else "author_defined_assembly"
    add("pdbx_struct_assembly", "id details oligomeric_details oligomeric_count", 1, details, "trimeric", 3)
    add("pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list",
        1, 1, ",".join("ABC" + glycerol + water))

    def atom(entity, label, pos, mon, name, occupancy="1.00", alt="."):
        add("atom_site", "pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id label_seq_id "
            "auth_seq_id pdbx_PDB_ins_code label_comp_id auth_comp_id label_atom_id auth_atom_id "
            "occupancy group_PDB label_alt_id Cartn_x Cartn_y Cartn_z",
            1, entity, label, label, pos, pos, "?", mon, mon, name, name,
            occupancy, "ATOM" if entity < 3 else "HETATM", alt, 1, 2, 3)
        if occupancy == "0.00":
            add("pdbx_unobs_or_zero_occ_atoms", EXCEPTION_FIELDS + " auth_atom_id label_atom_id label_alt_id",
                1, "Y", 0, label, mon, pos, "?", label, mon, pos, name, name, "?" if alt == "." else alt)

    fields = "id type src_method pdbx_number_of_molecules"
    for entity, labels, component in [(3, glycerol, "GOL"), (4, water, "HOH")]:
        if entity == 3:
            add("entity", fields, entity, "non-polymer", "syn", len(glycerol))
        else:
            add("entity", fields, entity, "water", "nat", 277 if is_i else 206)
        add("pdbx_entity_nonpoly", "entity_id comp_id", entity, component)
        for label in labels:
            add("struct_asym", "id entity_id", label, entity)
            atom(entity, label, ".", component, "O")

    first = {"A": 29 if is_i else 28, "B": 21 if is_i else 18, "C": 1}
    for entity, labels, sequence in [(1, "AB", PROTEIN), (2, "C", RNAS[pdb])]:
        protein = entity == 1
        accession = "O43809" if protein else pdb
        add("entity", fields, entity, "polymer", "man" if protein else "syn", len(labels))
        add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can pdbx_target_identifier nstd_monomer nstd_linkage",
            entity, "polypeptide(L)" if protein else "polyribonucleotide", ",".join(labels),
            sequence, sequence, "?", "no", "no")
        add("struct_ref", "id db_name pdbx_db_accession pdbx_db_isoform entity_id db_code "
            "pdbx_align_begin pdbx_seq_one_letter_code", entity, "UNP" if protein else "PDB", accession,
            "?", entity, "CPSF5_HUMAN" if protein else pdb, 1 if protein else "?", sequence)
        for pos, base in enumerate(sequence, 1):
            add("entity_poly_seq", "entity_id num mon_id", entity, pos, "LEU" if protein else base)
        for label in labels:
            add("struct_asym", "id entity_id", label, entity)
            add("struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
                "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
                "pdbx_auth_seq_align_end pdbx_seq_align_beg_ins_code pdbx_seq_align_end_ins_code "
                "pdbx_db_align_beg_ins_code pdbx_db_align_end_ins_code", "ABC".index(label) + 1,
                entity, pdb, label, 1, len(sequence), accession, 1, len(sequence), 1, len(sequence),
                "?", "?", "?", "?")
            for pos, base in enumerate(sequence, 1):
                mon = "LEU" if protein else base
                missing = pos < first[label]
                auth = ("?", "?", "?") if missing else (pos, mon, mon)
                add("pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                    "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code",
                    label, entity, pos, mon, pos, *auth, label, ".")
                if missing:
                    add("pdbx_unobs_or_zero_occ_residues", EXCEPTION_FIELDS,
                        1, "Y", 1, label, mon, pos, "?", label, mon, pos)
                    continue
                key = label, pos
                if not is_i and key == ("C", 1):
                    for name in ["C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'"]:
                        atom(entity, label, pos, mon, name)
                else:
                    atom(entity, label, pos, mon, "X")
                alternates = cf.ALTERNATES[pdb].get(key, "").split()
                for name in alternates:
                    a, b = ("0.70", "0.30") if key == ("B", 78) else ("0.50", "0.50")
                    if key == ("A", 218) and name == "CD1":
                        a = "0.00"
                    atom(entity, label, pos, mon, name, a, "A")
                    atom(entity, label, pos, mon, name, b, "B")
                for name in cf.ZERO[pdb].get(key, "").split():
                    if name not in alternates:
                        atom(entity, label, pos, mon, name, "0.00")
    return cif


def prepare_cfim25(root, monkeypatch):
    folder = root / "partner469"
    folder.mkdir(mode=0o700)
    article = f"""<PubmedArticleSet><PubmedArticle>
    <MedlineCitation><PMID>{cf.PMID}</PMID><Article><ArticleTitle>{cf.TITLE}</ArticleTitle>
    <Abstract><AbstractText>CFI(m)25 homodimer with UGUACC and CUGUAC RNA</AbstractText></Abstract>
    </Article></MedlineCitation><PubmedData><ArticleIdList><ArticleId IdType="doi">{cf.DOI}</ArticleId>
    <ArticleId IdType="pmc">{cf.PMCID}</ArticleId><ArticleId IdType="pubmed">{cf.PMID}</ArticleId>
    </ArticleIdList></PubmedData></PubmedArticle></PubmedArticleSet>"""
    paper = f"""<meta name="citation_pmid" content="{cf.PMID}"><meta name="citation_doi" content="{cf.DOI}">
    <link rel="canonical" href="https://pmc.ncbi.nlm.nih.gov/articles/{cf.PMCID}/">
    <section id="SEC1"><section id="sec2"><figure id="F1"><figcaption>{CAPTION}</figcaption></figure>
    <p>{PARAGRAPH}</p></section></section>"""
    monkeypatch.setattr(cf, "TEXT_SHA256", (cf.digest(PARAGRAPH), cf.digest(CAPTION)))
    monkeypatch.setattr(cf, "PROTEIN_SHA256", cf.digest(PROTEIN))
    monkeypatch.setattr(cf, "RNA_SHA256", {k: cf.digest(v) for k, v in RNAS.items()})
    cifs = {pdb.encode(): synthetic(pdb) for pdb in RNAS}
    monkeypatch.setattr(cf, "read_cif", cifs.__getitem__)
    header = b"X-UniProt-Release: 2026_04\r\n"
    body = json.dumps(reference()).encode()
    data = {cf.ARTICLE: article.encode(), cf.PAPER: paper.encode(), cf.UNIPROT: body,
            **{name: pdb.encode() for pdb, name in cf.FILES.items()}}

    def sha(value):
        return hashlib.sha256(value).hexdigest()

    monkeypatch.setattr(cf, "DIGESTS", {k: sha(v) for k, v in data.items()})
    monkeypatch.setattr(cf, "HEADER_SHA256", sha(header))
    monkeypatch.setattr(cf, "RELEASE_AND_BODY", sha(header + body))
    for name, value in {**data, cf.HEADER: header}.items():
        (folder / name).write_bytes(value)
        (folder / name).chmod(0o600)
    result = cf.run(folder, apply=True)
    monkeypatch.setattr(series, "CFIM25_SHA256", sha(cf.encoded(result)))
    return folder, cifs


@pytest.fixture
def pair(tmp_path, monkeypatch):
    return prepare_cfim25(tmp_path.resolve(), monkeypatch)


def test_one_study(pair):
    folder, _ = pair
    saved = folder / "assessment.json"
    before = saved.stat().st_ino
    result = cf.run(folder)
    assert saved.read_bytes() == cf.encoded(result)
    assert saved.stat().st_ino == before
    assert all(value.encode() not in saved.read_bytes() for value in (PROTEIN, *RNAS.values()))
    example = result["example"]
    assert example["assayed_isoform"] is None
    assert example["protein_reference"]["mature_span"] == [2, 227]
    i, g = (example["deposits"][pdb] for pdb in ("3MDI", "3MDG"))
    assert i["rna"]["motif_span"] == [1, 4] and g["rna"]["motif_span"] == [2, 5]
    for deposit in (i, g):
        assert [p["chain"] for p in deposit["alignments"]] == ["A", "B"]
        assert deposit["rna"]["transcript"] is None
    assert i["reported_crystal_contacts"]["G_A_interaction"] == [2, 6]
    assert g["reported_crystal_contacts"]["G_A_interaction"] == [3, 5]
    assert i["reported_crystal_contacts"]["adjacent_dimer_B_s_pocket"] == [4, 5]
    assert g["reported_crystal_contacts"]["adjacent_dimer_B_s_pocket"] == [6]
    assert i["assembly"]["chains"]["C"]["mixed_occupancy"] == []
    assert g["assembly"]["chains"]["C"]["mixed_occupancy"] == [[1, 1]]


@pytest.mark.parametrize(("field", "index", "bad"), [
    ("entry.id", 0, "3MDI"), ("citation.pdbx_database_id_PubMed", 0, "123"),
    ("citation.pdbx_database_id_DOI", 0, "other"), ("pdbx_audit_revision_history.minor_revision", 2, "3"),
    ("struct_ref_seq.db_align_beg", 1, "2"), ("struct_ref_seq.pdbx_auth_seq_align_end", 0, "226"),
    ("struct_ref_seq.pdbx_strand_id", 1, "A"), ("struct_ref.pdbx_db_isoform", 0, "O43809-1"),
    ("struct_ref.pdbx_seq_one_letter_code", 0, "K" * 227), ("entity_poly.pdbx_seq_one_letter_code", 1, "C"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,C,D,E,F,G,H,I"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,B,C,C,D,E,F,G,H,I"),
    ("pdbx_struct_oper_list.symmetry_operation", 0, "-x,y,z"), ("entity.src_method", 3, "man"),
    ("entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id", 0, "562"), ("atom_site.occupancy", -1, "0.00"),
])
def test_reject_wrong_deposit(pair, field, index, bad):
    folder, cifs = pair
    cifs[b"3MDG"]["_" + field][index] = bad
    with pytest.raises(ValueError):
        cf.run(folder)


@pytest.mark.parametrize("field", ["_atom_site.occupancy", "_pdbx_unobs_or_zero_occ_atoms.label_alt_id"])
def test_zero_alternate(pair, field):
    folder, cifs = pair
    cif = cifs[b"3MDI"]
    if field == "_atom_site.occupancy":
        index = cif["_atom_site.label_atom_id"].index("CD1", cif["_atom_site.label_seq_id"].index("218"))
        cif[field][index] = "0.50"
    else:
        cif[field][cif[field].index("A")] = "B"
    with pytest.raises(ValueError):
        cf.run(folder)


@pytest.mark.parametrize(("before", "after"), [
    ("sec2", "other"), ("F1", 'other" id="F1'), (CAPTION, "changed"), (PARAGRAPH, PARAGRAPH + " ignored"),
    (cf.PMID, "123"), (cf.DOI, "other"),
])
def test_misattributed_evidence(pair, before, after):
    folder, _ = pair
    paper = (folder / cf.PAPER).read_text().replace(before, after)
    with pytest.raises(ValueError):
        cf.evidence((folder / cf.ARTICLE).read_bytes(), paper.encode(), RNAS)


@pytest.mark.parametrize("index", [0, 1])
def test_missing_cross_reference(pair, index):
    entry = reference()
    entry["uniProtKBCrossReferences"].pop(index)
    with pytest.raises(ValueError, match="links"):
        cf.reference(entry, RNAS)


@pytest.mark.parametrize("name", [*cf.DIGESTS, cf.HEADER])
def test_source_drift(pair, name):
    folder, _ = pair
    (folder / name).write_bytes(b"drift")
    with pytest.raises(ValueError):
        cf.run(folder)
