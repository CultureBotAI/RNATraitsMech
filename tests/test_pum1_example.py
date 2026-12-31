"""Check synthetic 1M8Y-shaped inputs and private output for #368, 2026-12-31 UTC."""

import gzip
import hashlib
import io
import json
import xml.etree.ElementTree as ET

import pytest
from Bio.PDB import MMCIFIO

from scripts.adhoc import verify_pum1_example as checker

RNA = "ACGU" * 2 + "AC"
SEGMENT = "K" * 340 + "YM" + "Q" * 7
REFERENCE = "L" * 827 + SEGMENT + "L" * 10
RNA_NAMES = {"A": "ADE", "U": "URI", "G": "GUA", "C": "CYT"}
PROTEIN_NAMES = {"K": "LYS", "Y": "TYR", "M": "MET", "Q": "GLN"}


@pytest.fixture
def entry():
    features = []
    for kind, name, start, end, evidence in checker.FEATURES:
        features.append({
            "type": kind, "description": name,
            "location": {"start": {"value": start, "modifier": "EXACT"},
                         "end": {"value": end, "modifier": "EXACT"}},
            "evidences": [{"evidenceCode": code, "source": source, "id": identifier}
                          for code, source, identifier in evidence],
        })
    return {
        "primaryAccession": "Q14671", "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"taxonId": 9606}, "genes": [{"geneName": {"value": "PUM1"}}],
        "entryAudit": {"entryVersion": 213, "sequenceVersion": 3},
        "comments": [{"commentType": "ALTERNATIVE PRODUCTS", "isoforms": [
            {"isoformIds": ["Q14671-1"], "isoformSequenceStatus": "Displayed"},
            {"isoformIds": ["Q14671-2"], "isoformSequenceStatus": "Described"},
        ]}],
        "sequence": {"length": 1186, "value": REFERENCE}, "features": features,
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1M8Y", "properties": [
            {"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "2.60 A"},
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
    return f"""<PubmedArticleSet><PubmedArticle>
    <MedlineCitation><PMID>{checker.PMID}</PMID><Article><ArticleTitle>{checker.TITLE}</ArticleTitle>
    <Abstract><AbstractText>Test Pumilio1, bound to a high-affinity RNA ligand with eight repeats.
    </AbstractText></Abstract></Article></MedlineCitation>
    <PubmedData><ArticleIdList><ArticleId IdType="doi">{checker.DOI}</ArticleId>
    <ArticleId IdType="pubmed">{checker.PMID}</ArticleId></ArticleIdList></PubmedData>
    </PubmedArticle></PubmedArticleSet>""".encode()


@pytest.fixture
def cif(monkeypatch):
    """Use invented polymers and model extra atoms only at the three partial positions."""
    monkeypatch.setattr(checker, "RNA_SHA256", hashlib.sha256(RNA.encode()).hexdigest())
    data = {}

    def add(category, fields, *values):
        for field, value in zip(fields.split(), values, strict=True):
            data.setdefault(f"_{category}.{field}", []).append(str(value))

    add("entry", "id", "1M8Y")
    add("exptl", "method", "X-RAY DIFFRACTION")
    add("refine", "ls_d_res_high", "2.60")
    add("pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date",
        "Structure model", 1, 3, "2024-02-14")
    add("citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
        "primary", checker.PMID, checker.DOI.upper(), checker.TITLE.rstrip(".").upper())
    for row in ("1 polymer syn", "2 polymer man", "3 water nat"):
        add("entity", "id type src_method", *row.split())
    add("entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", 2, 9606)
    for row in ((1, "UNP", "Q14671", 2, "?", 828, REFERENCE[827:]),
                (2, "PDB", "1M8Y", 1, "?", "?", "?")):
        add("struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform "
            "pdbx_align_begin pdbx_seq_one_letter_code", *row)

    add("pdbx_struct_oper_list", "id type", 1, "identity operation")
    for i, group in enumerate(("A,C,E,G", "B,D,F,H"), 1):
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
    for entity, kind, labels, authors, sequence, offset, first, ref, accession in (
        (1, "polyribonucleotide", "AB", "CD", RNA, 10, 3, 2, "1M8Y"),
        (2, "polypeptide(L)", "CD", "AB", SEGMENT, 827, 1, 1, "Q14671"),
    ):
        end = len(sequence)
        add("entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
            "pdbx_seq_one_letter_code_can pdbx_target_identifier",
            entity, kind, ",".join(authors), sequence, sequence, "?")
        names = [PROTEIN_NAMES[aa] for aa in sequence] if entity == 2 else list(sequence)
        for pos, mon in enumerate(names, 1):
            add("entity_poly_seq", "entity_id num mon_id", entity, pos, mon)
        for i, (label, author) in enumerate(zip(labels, authors, strict=True), first):
            add("struct_asym", "id entity_id", label, entity)
            add("struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
                "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
                "pdbx_auth_seq_align_end", i, ref, "1M8Y", author, 1, end, accession,
                1 + offset, end + offset, 1 + offset, end + offset)
            for pos, mon in enumerate(names, 1):
                number = pos + offset
                missing = pos > {"A": 10, "B": 10, "C": 341, "D": 342}[label]
                partial = pos == 341 or (pos == 342 and label == "D")
                # Alternate names belong only to auth_mon_id in the sequence scheme.
                auth_mon = "ALA" if partial else RNA_NAMES.get(mon, mon)
                auth = ("?", "?", "?") if missing else (number, mon, auth_mon)
                add("pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
                    "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code",
                    label, entity, pos, mon, number, *auth, author, ".")
                residue = (author, mon, number, "?", label, mon, pos)
                if missing:
                    add("pdbx_unobs_or_zero_occ_residues", flags, 1, "Y", 1, *residue)
                    continue
                atoms = ["P" if entity == 1 else "CA"]
                if partial:
                    atoms = ["N", "CA", "C", "O", "CB"]
                    absent = "CG CD1 CD2 CE1 CE2 CZ OH" if pos == 341 else "CG SD CE"
                    for atom in absent.split():
                        add("pdbx_unobs_or_zero_occ_atoms", flags + " auth_atom_id label_atom_id",
                            1, "Y", 1, *residue, atom, atom)
                for atom in atoms:
                    add("atom_site", fields, 1, entity, label, author, pos, number, "?", mon, mon,
                        atom, atom, 1, "ATOM", ".", 1, 2, -1)
    return data


@pytest.fixture
def workspace(tmp_path, monkeypatch, entry, article, cif):
    path = tmp_path.resolve() / "private"
    path.mkdir(mode=0o700)
    writer, stream = MMCIFIO(), io.StringIO()
    writer.set_dict({"data_": "1M8Y", **cif})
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
    assert not (workspace / "assessment.json").exists()
    example = preview["example"]
    protein, ref, rna = example["assayed_protein"], example["protein_reference"], example["rna"]
    assert protein["matched_residues"] == 349
    assert protein["label_span"] == [1, 349]
    assert protein["reference_span"] == protein["author_span"] == [828, 1176]
    assert rna["label_span"] == [1, 10] and rna["author_span"] == [11, 20]
    assert ref["displayed"] == "Q14671-1" and protein["assayed_isoform"] is None
    assert rna["transcript"] is rna["taxon"] is None
    differences = protein["scheme_discrepancies"]
    assert sorted(differences, key=lambda d: (d["label_chain"], d["label_position"])) == [
        {"label_chain": chain, "label_position": pos, "author_position": number,
         "deposited_monomer": name, "scheme_author_monomer": "ALA", "interpretation": "unresolved"}
        for chain, pos, number, name in (("C", 341, 1168, "TYR"), ("D", 341, 1168, "TYR"),
                                         ("D", 342, 1169, "MET"))
    ]
    for part, field, sequence in (
        (rna, "sequence_sha256", RNA), (protein, "segment_sha256", SEGMENT),
        (ref, "sequence_sha256", REFERENCE),
    ):
        assert part[field] == hashlib.sha256(sequence.encode()).hexdigest()
        assert sequence not in json.dumps(example)
    first, second = example["assemblies"]
    for assembly, labels, authors in ((first, "AC", "CA"), (second, "BD", "DB")):
        assert assembly["rna"]["with_coordinates"] == [[1, 10]]
        for role, label, author in zip(("rna", "protein"), labels, authors, strict=True):
            assert assembly[role]["label_chain"] == label
            assert assembly[role]["author_chain"] == author
    for assembly, last in ((first, 341), (second, 342)):
        assert assembly["protein"]["with_coordinates"] == [[1, last]]
        assert assembly["protein"]["missing"] == [[last + 1, 349]]
        assert assembly["protein"]["with_unobserved_atoms"] == [[341, last]]


def test_repeat_boundaries_and_evidence(workspace):
    example = checker.run(workspace)["example"]
    domain, *repeats = example["protein_reference"]["features"]
    assert domain["type"] == "Domain" and domain["description"] == "PUM-HD"
    assert domain["reference_span"] == [828, 1168]
    assert domain["evidences"] == [
        {"evidenceCode": "ECO:0000255", "source": "PROSITE-ProRule", "id": "PRU00318"},
    ]
    assert len(repeats) == 8
    # Positions 1100–1102 are between repeats. The eighth repeat spans 40 residues.
    spans = [[848 + 36 * i, 883 + 36 * i] for i in range(7)] + [[1103, 1142]]
    for i, (feature, span) in enumerate(zip(repeats, spans, strict=True), 1):
        assert feature["type"] == "Repeat" and feature["description"] == f"Pumilio {i}"
        assert feature["reference_span"] == span
        assert len(feature["evidences"]) == 2
        assert {(e["evidenceCode"], e["source"], e["id"]) for e in feature["evidences"]} == {
            ("ECO:0000255", "PROSITE-ProRule", "PRU00317"), ("ECO:0000269", "PubMed", "21397187"),
        }
    assert example["study"]["pmid"] == "12202039"


def test_repeat_cannot_be_relabelled_as_domain(entry):
    entry["features"][-1]["type"] = "Domain"
    with pytest.raises(ValueError):
        checker.check_repeats(entry, [828, 1176])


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
    ("pdbx_audit_revision_history.minor_revision", "4"), ("entity_poly_seq.mon_id", "LEU"),
    ("exptl.method", "SOLUTION NMR"), ("refine.ls_d_res_high", "2.40"),
    ("struct_ref_seq.db_align_beg", "827"), ("struct_ref_seq.pdbx_auth_seq_align_end", "1177"),
    ("struct_ref_seq.seq_align_beg", "2"), ("pdbx_poly_seq_scheme.pdb_seq_num", "349"),
    ("pdbx_struct_assembly_gen.asym_id_list", "A,D,F,H"),
    ("pdbx_struct_assembly_gen.asym_id_list", "B,D,E,G"), ("atom_site.auth_seq_id", "342"),
    ("atom_site.auth_asym_id", "A"), ("atom_site.auth_comp_id", "ALA"),
    ("pdbx_unobs_or_zero_occ_atoms.auth_seq_id", "342"),
    ("pdbx_unobs_or_zero_occ_residues.auth_seq_id", "349"),
])
def test_inconsistent_deposit(cif, field, bad):
    cells = cif["_" + field]
    assert cells[-1] != bad
    cells[-1] = bad
    with pytest.raises(ValueError):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE))


@pytest.mark.parametrize(("field", "bad"), [
    ("struct_ref.pdbx_align_begin", "827"), ("struct_ref.pdbx_seq_one_letter_code", SEGMENT),
    ("struct_ref.pdbx_seq_one_letter_code", REFERENCE[827:-1] + "K"),
    ("struct_ref_seq.db_align_beg", "1"), ("struct_ref_seq.pdbx_auth_seq_align_beg", "1"),
    ("atom_site.auth_seq_id", "1"), ("atom_site.auth_comp_id", "ADE"),
])
def test_wrong_reference_or_rna_numbering(cif, field, bad):
    cells = cif["_" + field]
    index = cif["_atom_site.label_asym_id"].index("A") if field.startswith("atom_site.") else 0
    assert cells[index] != bad
    cells[index] = bad
    with pytest.raises(ValueError):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE))


@pytest.mark.parametrize(("chain", "pos", "bad"), [
    ("A", 1, "A"), ("B", 2, "ADE"), ("C", 341, "TYR"), ("D", 341, "TYR"),
    ("D", 342, "MET"), ("C", 340, "ALA"), ("C", 342, "ALA"),
])
def test_author_component_exceptions_are_local(cif, chain, pos, bad):
    prefix = "_pdbx_poly_seq_scheme."
    keys = list(zip(cif[prefix + "asym_id"], cif[prefix + "seq_id"], strict=True))
    index = keys.index((chain, str(pos)))
    components = cif[prefix + "auth_mon_id"]
    assert components[index] != bad
    components[index] = bad
    with pytest.raises(ValueError):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE))


@pytest.mark.parametrize("category", ["atom_site", "pdbx_unobs_or_zero_occ_atoms"])
@pytest.mark.parametrize(("chain", "pos"), [("C", "341"), ("D", "341"), ("D", "342")])
@pytest.mark.parametrize("change", ["rename", "extra", "missing", "padded-extra"])
def test_partial_residue_requires_exact_atom_names(cif, category, chain, pos, change):
    prefix = f"_{category}."
    keys = list(zip(cif[prefix + "label_asym_id"], cif[prefix + "label_seq_id"], strict=True))
    index = keys.index((chain, pos))
    for name, column in cif.items():
        if not name.startswith(prefix):
            continue
        if change == "missing":
            column.pop(index)
            continue
        extra = change in {"extra", "padded-extra"}
        if extra:
            column.append(column[index])
            if change == "padded-extra" and name == prefix + "label_seq_id":
                column[-1] = "0" + pos
        if name.endswith("_atom_id"):
            column[-1 if extra else index] = "XX"
    with pytest.raises(ValueError):
        checker.crystal(cif, *checker.polymers(cif, REFERENCE))


@pytest.mark.parametrize(("entity", "replacement"), [
    (0, RNA[:-1] + "U"), (1, "A" + SEGMENT[1:]), (1, SEGMENT[:-1] + "K"),
])
def test_wrong_polymer(cif, entity, replacement):
    for suffix in ("", "_can"):
        cif["_entity_poly.pdbx_seq_one_letter_code" + suffix][entity] = replacement
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE)


@pytest.mark.parametrize("position", [828, 1176])
def test_both_ends_of_reference_including_missing_residues(cif, position):
    with pytest.raises(ValueError):
        checker.polymers(cif, REFERENCE[:position - 1] + "R" + REFERENCE[position:])


@pytest.mark.parametrize("change", ["version", "chains", "citation", "study", "displayed", "two_displayed"])
def test_uniprot_reference(entry, change):
    assert checker.reference(entry) == REFERENCE
    if change == "version":
        entry["entryAudit"]["sequenceVersion"] = 2
    elif change == "chains":
        entry["uniProtKBCrossReferences"][0]["properties"][2]["value"] = "A/B=827-1176"
    elif change == "citation":
        entry["references"][0]["citation"]["citationCrossReferences"][0]["id"] = "21397187"
    elif change == "displayed":
        entry["comments"][0]["isoforms"][0]["isoformIds"] = ["Q14671-2"]
    elif change == "two_displayed":
        entry["comments"][0]["isoforms"][1]["isoformSequenceStatus"] = "Displayed"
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


@pytest.mark.parametrize("phrase", [b"Pumilio1", b"RNA ligand", b"eight repeats"])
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
