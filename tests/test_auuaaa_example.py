"""Test the #452 reader and #453 two-study replay with artificial inputs, 2027-01-02 UTC."""

import hashlib
import json

import pytest
from test_aauaaa_example import deposit, prepare_complex

from scripts.adhoc import verify_aauaaa_example as first
from scripts.adhoc import verify_auuaaa_example as variant
from scripts.adhoc import verify_partner_series as series

PAPER = """<article><front><article-meta>
<article-id pub-id-type="pmcid">PMC9745836</article-id>
<article-id pub-id-type="pmid">36130077</article-id>
<article-id pub-id-type="doi">10.1261/rna.079322.122</article-id>
<title-group><article-title>Molecular basis for the recognition of the AUUAAA polyadenylation signal by
mPSF</article-title></title-group></article-meta></front><body>
<fig id="RNA079322GUTF1"><caption>CPSF160–WDR33–CPSF30–AUUAAA.
Isoform 2 studied here lacks residues 191–215</caption></fig>
<sec><title>RESULTS</title>
<sec><title>Overall structure of human mPSF in complex with AUUAAA</title>
<p>Artificial AUUAAA example GAUUAAACGGG, 2.53.
Fip1 in the sample was not present in the EM density.</p></sec>
<sec><title>Binding mode of AUUAAA</title>
<p>AUUAAA has well-defined EM density (Fig. 2A) plus the 5′ phosphate (C7).</p>
<p>AUUAAA contacts ZF2 of CPSF30 and WDR33 (Fig. 2C).</p></sec></sec>
<sec><title>Protein expression and purification</title>
<p>CPSF30 (isoform 2), carboxy-terminal His tag</p></sec>
<sec><title>Model building and refinement</title><p>PDB 6DNH starting model for AUUAAA</p></sec>
</body></article>"""


def sha(data):
    return hashlib.sha256(data).hexdigest()


def prepare_variant(root, monkeypatch, *, save=True):
    """Use identical bytes for the earlier control, references and headers, plus a separate full text."""
    folder = root / "partner452"
    folder.mkdir(mode=0o700)
    inputs = {}
    for name in (*variant.DIGESTS, *(key + ".headers" for key in first.HEADERS)):
        data = PAPER.encode() if name == variant.PAPER else (root / "partner434" / name).read_bytes()
        (folder / name).write_bytes(data)
        (folder / name).chmod(0o600)
        if name in variant.DIGESTS:
            inputs[name] = sha(data)
    cif = deposit("8E3I")
    monkeypatch.setattr(variant, "DIGESTS", inputs)
    # Pin the positive fixture separately so a simulated file refresh cannot rewrite its claims.
    monkeypatch.setattr(variant, "PASSAGES_SHA256",
                        "3f1e87079e201f2f285222bf445bc05291e6b56f9c85a8c041f0648de0fb8114")
    monkeypatch.setattr(variant, "HEADERS", first.HEADERS.copy())
    monkeypatch.setattr(variant, "read_cif", {b"control": cif}.__getitem__)
    if save:
        result = variant.run(folder, apply=True)
        monkeypatch.setattr(series, "AUUAAA_SHA256", sha(series.encoded(result)))
    return folder, cif


@pytest.fixture
def study(tmp_path, monkeypatch):
    root = tmp_path.resolve()
    _, earlier = prepare_complex(root, monkeypatch)
    folder, cif = prepare_variant(root, monkeypatch, save=False)
    return folder, cif, earlier


def test_separate_variant_preview_save_and_replay(study, monkeypatch):
    folder, _, earlier = study
    path = folder / "assessment.json"
    result = variant.run(folder)
    assert not path.exists()
    data = result["example"]
    assert data["study"]["starting_model_pdb"] == "6DNH"
    assert data["study"]["emdb"] == "EMD-27866"
    assert data["sample_only"]["observed_in_density"] is False
    rna = data["rna"]
    assert rna["bound"] is True and rna["exact_aauaaa_match"] is False
    assert rna["label_span"] == [1, 11] and rna["author_span"] == [0, 10]
    assert rna["motif_span"] == [2, 7]
    assert rna["reported_density"] == {
        "source": "PMC9745836", "figure": "2A", "ordered": [2, 7], "following_phosphate": 8,
    }
    assert rna["synthetic"] is True and rna["taxon"] is None and rna["transcript"] is None
    assert data["assembly"]["polymers"]["C"] == {
        "author": "E", "modeled": [[2, 8]], "missing": [[1, 1], [9, 11]], "with_unobserved_atoms": [[8, 8]],
    }
    a, d, b = data["partners"]
    assert (a["chain"], d["chain"], b["chain"]) == ("A", "D", "B")
    assert d["author_chain"] == "B" and b["author_chain"] == "C"
    assert d["alignment"]["expression_tag"] is None and b["alignment"]["expression_tag"] == [1, 1]
    assert b["gene"] == "CPSF4" and b["assayed_isoform"] == "O95639-2"
    assert b["alignment"]["reference_length"] == 244 and b["protein_reference"]["length"] == 269
    old = earlier["example"]["partners"][2]
    assert old["assayed_isoform"] == b["assayed_isoform"]
    assert old["isoform_evidence"]["source"] == "PMC5816196"
    assert b["isoform_evidence"]["source"] == "PMC9745836"
    assert variant.run(folder, apply=True) == result
    payload = series.encoded(result)
    assert path.read_bytes() == payload and path.stat().st_mode & 0o777 == 0o600
    before = path.stat()
    monkeypatch.setattr(series, "AUUAAA_SHA256", sha(payload))
    series.check_variant(folder, {}, earlier)
    variant.run(folder, apply=True)
    assert (path.stat().st_ino, path.stat().st_mtime_ns) == (before.st_ino, before.st_mtime_ns)
    path.write_bytes(b"{}")
    with pytest.raises(ValueError, match="Saved assessment differs"):
        series.check_variant(folder, {}, earlier)
    with pytest.raises(ValueError, match="conflicting observation"):
        variant.run(folder, apply=True)
    assert path.read_bytes() == b"{}"


@pytest.mark.parametrize(("field", "index", "changed"), [
    ("struct_ref_seq.seq_align_beg", 1, "1"), ("struct_ref.pdbx_db_isoform", 1, "?"),
    ("struct_ref_seq.pdbx_strand_id", 1, "B"), ("struct_ref_seq_dif.align_id", 0, "3"),
    ("pdbx_struct_assembly_gen.asym_id_list", 0, "A,B,C,E,F,G"),
    ("pdbx_database_related.db_id", 0, "EMD-7112"), ("em_3d_fitting_list.pdb_entry_id", 0, "8E3I"),
    ("pdbx_entity_src_syn.ncbi_taxonomy_id", 0, "10633"), ("entity.src_method", 2, "man"),
    ("em_3d_reconstruction.resolution", 0, "3.4"), ("citation.pdbx_database_id_PubMed", 0, "29208711"),
    ("pdbx_audit_revision_history.minor_revision", 0, "0"),
    ("pdbx_unobs_or_zero_occ_atoms.label_seq_id", 0, "7"),
    ("pdbx_unobs_or_zero_occ_atoms.label_atom_id", 0, "OP1"),
    ("pdbx_unobs_or_zero_occ_residues.label_seq_id", 0, "7"),
])
def test_archive_drift(study, field, index, changed):
    folder, cif, _ = study
    column = cif["_" + field]
    assert column[index] != changed
    column[index] = changed
    with pytest.raises(ValueError):
        variant.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


def test_extra_base_with_zero_padded_position_cannot_evade_partial_check(study):
    folder, cif, _ = study
    index = cif["_atom_site.label_atom_id"].index("OP1")
    for key, values in cif.items():
        if key.startswith("_atom_site."):
            values.append(values[index])
    cif["_atom_site.label_seq_id"][-1] = "08"
    cif["_atom_site.label_atom_id"][-1] = cif["_atom_site.auth_atom_id"][-1] = "N1"
    with pytest.raises(ValueError, match="numbering|partial nucleotide"):
        variant.run(folder, apply=True)
    assert not (folder / "assessment.json").exists()


def test_partial_position_cannot_include_a_base(study):
    folder, cif, _ = study
    i = cif["_atom_site.label_atom_id"].index("OP1")
    for key in ("label_atom_id", "auth_atom_id"):
        cif["_atom_site." + key][i] = "N1"
    with pytest.raises(ValueError, match="partial nucleotide"):
        variant.run(folder)


@pytest.mark.parametrize(("before", "after", "diagnostic"), [
    ("PMC9745836", "PMC5816196", "full text identifiers"),
    ("36130077", "29208711", "full text identifiers"),
    ("079322", "079323", "full text identifiers"),
    ("RNA079322GUTF1", "other", "unique evidence location"),
    ("191–215", "191–216", "Recheck evidence in"),
    ("isoform 2", "isoform 1", "Recheck evidence in"),
    ("ZF2 of CPSF30", "ZF2 of CPSF160", "Recheck evidence in"),
    ("PDB 6DNH", "PDB 8E3I", "Recheck evidence in"),
    ("C7", "C6", "Recheck evidence in"),
    ("Fig. 2A", "Fig. 2B", "Recheck evidence in"),
    ("well-defined EM density", "unclear EM density", "Recheck evidence in"),
    ("not present", "visible", "Recheck evidence in"),
    ("5′ phosphate", "base", "Recheck evidence in"),
    # These changes leave every anchor intact. Only the passage fingerprint should catch them here.
    ("GAUUAAACGGG", "CAUUAAACGGG", "six primary evidence passages"),
    ("has well-defined", "lacks well-defined", "six primary evidence passages"),
    ("contacts", "does not contact", "six primary evidence passages"),
    ("Fip1 in the sample was", "Fip1 was visible but CPSF30 was", "six primary evidence passages"),
])
def test_repinned_paper_disagrees(study, before, after, diagnostic):
    folder, _, _ = study
    assert before in PAPER
    data = PAPER.replace(before, after, 1).encode()
    (folder / variant.PAPER).write_bytes(data)
    variant.DIGESTS[variant.PAPER] = sha(data)
    with pytest.raises(ValueError, match=diagnostic):
        variant.run(folder)


def test_paper_and_deposit_must_agree_outside_the_motif(study):
    folder, cif, _ = study
    for field in ("pdbx_seq_one_letter_code", "pdbx_seq_one_letter_code_can"):
        cif["_entity_poly." + field][2] = "CAUUAAACGGG"
    with pytest.raises(ValueError, match="paper and deposited RNA differ"):
        variant.run(folder)


def test_variant_must_not_be_exact_aauaaa(study):
    folder, cif, _ = study
    for field in ("pdbx_seq_one_letter_code", "pdbx_seq_one_letter_code_can"):
        cif["_entity_poly." + field][2] = "GAAUAAACGGG"
    with pytest.raises(ValueError, match="variant"):
        variant.run(folder)


def test_author_chain_in_uniprot_cannot_be_the_label(study):
    folder, _, _ = study
    name = "Q9C0J8.json"
    record = json.loads((folder / name).read_bytes())
    for ref in record["uniProtKBCrossReferences"]:
        if ref["id"] == "8E3I":
            ref["properties"][1]["value"] = "D=1-572"
    data = json.dumps(record).encode()
    (folder / name).write_bytes(data)
    variant.DIGESTS[name] = sha(data)
    header = (folder / (name + ".headers")).read_bytes()
    variant.HEADERS[name] = sha(header), sha(header.splitlines(keepends=True)[2] + data)
    with pytest.raises(ValueError, match="cross-reference"):
        variant.run(folder)


@pytest.mark.parametrize(("fault", "diagnostic"), [
    ("pmid", "Repeated study"), ("doi", "Repeated study"), ("earlier", "Repeated study"),
    ("control", "bound variant"), ("bound", "bound variant"), ("exact", "bound variant"),
    ("template", "provenance"), ("native", "provenance"), ("source", "source versions"),
    ("missing", "identities"), ("role", "variant chains"), ("chain", "variant chains"),
    ("extra_a", "unresolved 8E3I partner"), ("extra_d", "unresolved 8E3I partner"),
    ("old_source", "earlier assayed isoform"), ("new_source", "independent 8E3I"),
    ("old_isoform", "earlier assayed isoform"), ("isoform", "variant chains"),
    ("segment", "repeated reference"), ("release", "repeated reference"),
    ("length", "full reference metadata"), ("coverage", "reviewed 8E3I"),
])
def test_identical_bad_reports(study, monkeypatch, fault, diagnostic):
    folder, _, earlier = study
    result = variant.run(folder)
    data = result["example"]
    observed = {}
    frozen = sha(series.encoded(result))
    a, d, b = data["partners"]
    if fault == "pmid":
        observed["x"] = ("36130077", "other", "other", "other")
    elif fault == "doi":
        observed["x"] = ("other", variant.VARIANT_DOI.upper(), "other", "other")
    elif fault == "earlier":
        data["study"]["pdb"] = "6DNH"
    elif fault == "control":
        earlier["control"]["motif_span"] = [1, 6]
    elif fault == "bound":
        earlier["control"]["bound"] = data["rna"]["bound"] = False
    elif fault == "exact":
        earlier["control"]["exact_aauaaa_match"] = data["rna"]["exact_aauaaa_match"] = True
    elif fault == "template":
        data["study"]["starting_model_pdb"] = "8E3I"
    elif fault == "native":
        data["rna"]["taxon"] = "NCBITaxon:9606"
    elif fault == "source":
        data["source_sha256"]["O95639-2.fasta.headers"] = "7" * 64
    elif fault == "missing":
        data["partners"][0] = d
    elif fault == "role":
        a["role_source"] = "PMID:29208711"
    elif fault == "chain":
        d["chain"] = "B"
    elif fault == "old_isoform":
        earlier["example"]["partners"][2]["assayed_isoform"] = None
    elif fault in ("extra_a", "extra_d"):
        unresolved = a if fault == "extra_a" else d
        unresolved["isoform_evidence"] = earlier["example"]["partners"][2]["isoform_evidence"]
    elif fault == "old_source":
        earlier["example"]["partners"][2]["isoform_evidence"] = b["isoform_evidence"]
    elif fault == "new_source":
        b["isoform_evidence"] = earlier["example"]["partners"][2]["isoform_evidence"]
    elif fault == "isoform":
        b["assayed_isoform"] = None
    elif fault == "segment":
        d["alignment"]["reference_span"] = [16, 587]
    elif fault == "release":
        b["protein_reference"]["release"] = "2026_03"
    elif fault == "length":
        b["protein_reference"]["length"] = 244
    elif fault == "coverage":
        data["assembly"]["polymers"]["C"]["with_unobserved_atoms"] = []
    payload = series.encoded(result)
    path = folder / "assessment.json"
    path.write_bytes(payload)
    path.chmod(0o600)
    monkeypatch.setattr(variant, "run", lambda directory, *, apply: result)
    # Only the coverage case relies on the complete reviewed digest.
    monkeypatch.setattr(series, "AUUAAA_SHA256", frozen if fault == "coverage" else sha(payload))
    with pytest.raises(ValueError, match=diagnostic):
        series.check_variant(folder, observed, earlier)
