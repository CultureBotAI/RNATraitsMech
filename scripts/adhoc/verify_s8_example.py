"""Verify one private S8–16S RNA observation for #427, 2027-01-01 UTC.

Read the primary PubMed record, reviewed UniProtKB response and 1I6U revision 1.3.
Reconcile the deposited selenomethionines and the canonical protein independently.
Save one sequence-free assessment only on request.
"""

import argparse
import hashlib
import json
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.partner_crystal import Layout, assemblies, coverage, expect
from scripts.adhoc.partner_sources import check_study, primary_abstract, release, snapshots
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp/partner427"
UNIPROT, PDB, ARTICLE = "P54041.json", "1i6u-v1-3.cif.gz", "PMID_11478863.xml"
DIGESTS = {
    UNIPROT: "80d4b6c67230a889bf0825bab4060929d7c191df1d6e9e1579af2f2dccd9a9e6",
    PDB: "98fc8de1c5b16cd68c966d5428a32f2797c621fcc97b2477b5a50d78f4ad76a5",
    ARTICLE: "e4497f455ca313171093d50572f40af016d8804656c017e4c9f1f4972d1115d7",
}
HEADER = "P54041.json.headers"
HEADER_SHA256 = "1949663e18dfec194443c8e414b3cc0ce4e375eb08af55ddbd2b0584fb13195f"
RELEASE_AND_BODY = "3b34cd210be17261d5083561692008325f7211c6c516403b8e7e2b60422df04d"
RNA_SHA256 = "c4dea87dd79cc7a6187812ed5d5947126690238430d6313f4f819fbb202171e4"
DEPOSITED_SHA256 = "986d7df072c4cdf02f09ecd463fe766c32326199fca1f6b49ab03e4002f55dd4"
PROTEIN_SHA256 = "11b6dd4307cd0f353176d5671d043754dac150efba33aa33443680af2449263a"
PMID, DOI = "11478863", "10.1006/jmbi.2001.4877"
TITLE = ("Detailed analysis of RNA-protein interactions within the ribosomal protein S8-rRNA "
         "complex from the archaeon Methanococcus jannaschii.")
LAYOUT = Layout(
    "AB", "CD", "CD", "AB", protein_offset=0,
    nonpolymers={"3": ("SO4", tuple("EFGH")), "4": ("HOH", tuple("IJKL"))},
    extras=("E,I,K", "F,G,H,J,L"),
)
MSE_SITES = (41, 111)


def digest(value: str) -> str:
    return hashlib.sha256(value.encode("ascii")).hexdigest()


def check_article(data: bytes) -> None:
    abstract = primary_abstract(data, PMID, DOI, TITLE)
    terms = ("crystal structure", "ribosomal protein S8 bound to its target 16 S rRNA",
             "Methanococcus jannaschii", "2.6 A resolution", "minor groove of helix H21")
    if not all(term in abstract for term in terms):
        raise ValueError("Recheck the S8–RNA complex and the reported H21 interaction")


def check_chain(entry: dict) -> None:
    chains = [f for f in entry["features"] if f["type"] == "Chain"]
    if (len(chains) != 1 or chains[0]["featureId"] != "PRO_0000126540"
            or any(f["type"] == "Domain" for f in entry["features"])):
        raise ValueError("Reassess UniProtKB chain and domain annotations")
    for side, pos in (("start", 1), ("end", 130)):
        point = chains[0]["location"][side]
        if type(point["value"]) is not int or point["value"] != pos or point["modifier"] != "EXACT":
            raise ValueError("Recheck the full reference chain")


def reference(entry: dict) -> str:
    audit, sequence = entry["entryAudit"], entry["sequence"]
    name = entry["proteinDescription"]["recommendedName"]["fullName"]["value"]
    if (entry["primaryAccession"] != "P54041" or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 243232 or entry["genes"][0]["geneName"]["value"] != "rps8"
            or name != "Small ribosomal subunit protein uS8"
            or audit["entryVersion"] != 130 or type(audit["sequenceVersion"]) is not int
            or audit["sequenceVersion"] != 1 or len(sequence["value"]) != 130 or sequence["length"] != 130
            or digest(sequence["value"]) != PROTEIN_SHA256
            or any(c["commentType"] == "ALTERNATIVE PRODUCTS" for c in entry["comments"])):
        raise ValueError("Recheck the archaeal S8 reference")
    check_chain(entry)
    links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", "1I6U")]
    expected = [("Chains", "A/B=1-130"), ("Method", "X-ray"), ("Resolution", "2.60 A")]
    if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != expected:
        raise ValueError("Recheck UniProtKB structure link")
    check_study(entry, PMID, DOI, TITLE, "X-RAY CRYSTALLOGRAPHY")
    return sequence["value"]


def align(cif: dict, sequence: str) -> None:
    expect(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform pdbx_align_begin",
           [("1", "UNP", "P54041", "2", "?", "1"), ("2", "PDB", "1I6U", "1", "?", "?")])
    refs = rows(cif, "struct_ref", "id pdbx_seq_one_letter_code")
    if sorted((key, "".join(raw.split())) for key, raw in refs) != [("1", sequence), ("2", "?")]:
        raise ValueError("Recheck the archived protein reference")
    aligned = []
    for i, author in enumerate("ABCD", 1):
        ref, end, accession = ("1", "130", "P54041") if i <= 2 else ("2", "37", "1I6U")
        aligned.append((str(i), ref, "1I6U", author, "1", end, accession, "1", end, "1", end))
    expect(cif, "struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
           "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
           "pdbx_auth_seq_align_end", aligned)
    expect(cif, "struct_ref_seq", "pdbx_seq_align_beg_ins_code pdbx_seq_align_end_ins_code "
           "pdbx_db_align_beg_ins_code pdbx_db_align_end_ins_code", [("?", "?", "?", "?")] * 4)
    differences = [(str(i), "1I6U", "MSE", author, str(pos), "?", "UNP", "P54041", "MET", str(pos),
                    "modified residue", str(pos))
                   for i, author in enumerate("AB", 1) for pos in MSE_SITES]
    expect(cif, "struct_ref_seq_dif", "align_id pdbx_pdb_id_code mon_id pdbx_pdb_strand_id seq_num "
           "pdbx_pdb_ins_code pdbx_seq_db_name pdbx_seq_db_accession_code db_mon_id pdbx_seq_db_seq_num "
           "details pdbx_auth_seq_num", differences)


def polymers(cif: dict, sequence: str) -> tuple[str, str]:
    history = rows(cif, "pdbx_audit_revision_history",
                   "data_content_type major_revision minor_revision revision_date")
    models = [(int(a), int(b), date) for kind, a, b, date in history if kind == "Structure model"]
    if (cif["_entry.id"] != ["1I6U"] or not models or max(models) != (1, 3, "2024-10-09")
            or cif["_exptl.method"] != ["X-RAY DIFFRACTION"] or cif["_refine.ls_d_res_high"] != ["2.60"]):
        raise ValueError("Expected 1I6U revision 1.3")
    citations = rows(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title")
    if [row for row in citations if row[0] == "primary"] != [("primary", PMID, DOI, TITLE)]:
        raise ValueError("Recheck the primary 1I6U citation")
    expect(cif, "entity", "id type src_method", [
        ("1", "polymer", "syn"), ("2", "polymer", "man"), ("3", "non-polymer", "syn"), ("4", "water", "nat"),
    ])
    expect(cif, "entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id pdbx_host_org_ncbi_taxonomy_id",
           [("2", "2190", "562")])
    expect(cif, "pdbx_entity_src_syn", "entity_id ncbi_taxonomy_id", [("1", "?")])
    expect(cif, "entity_poly", "entity_id type pdbx_strand_id pdbx_target_identifier nstd_monomer", [
        ("1", "polyribonucleotide", "C,D", "?", "no"), ("2", "polypeptide(L)", "A,B", "?", "yes"),
    ])
    align(cif, sequence)
    sequences = {key: ("".join(raw.split()), "".join(canonical.split()))
                 for key, raw, canonical in rows(cif, "entity_poly", "entity_id pdbx_seq_one_letter_code "
                                                 "pdbx_seq_one_letter_code_can")}
    rna, canonical_rna = sequences["1"]
    if rna != canonical_rna or len(rna) != 37 or set(rna) - set("ACGU") or digest(rna) != RNA_SHA256:
        raise ValueError("Recheck the deposited 16S RNA fragment")
    deposited, canonical = sequences["2"]
    expected = "".join("(MSE)" if i in MSE_SITES else aa for i, aa in enumerate(sequence, 1))
    if (canonical != sequence or any(sequence[i - 1] != "M" for i in MSE_SITES)
            or deposited != expected or digest(deposited) != DEPOSITED_SHA256):
        raise ValueError("Recheck canonical S8 sequence and deposited modifications")
    return rna, deposited


def crystal(cif: dict, rna: str, sequence: str) -> list[dict]:
    chains = coverage(cif, rna, sequence, LAYOUT, selenomethionines=MSE_SITES, atom_table_absent=True)
    components = rows(cif, "chem_comp", "id type name")
    if [row for row in components if row[0] == "MSE"] != [("MSE", "L-peptide linking", "SELENOMETHIONINE")]:
        raise ValueError("Recheck the MSE component")
    expect(cif, "pdbx_struct_mod_residue", "label_asym_id label_comp_id label_seq_id auth_asym_id "
           "auth_comp_id auth_seq_id PDB_ins_code parent_comp_id details",
           [(label, "MSE", str(i), author, "MSE", str(i), "?", "MET", "SELENOMETHIONINE")
            for label, author in (("C", "A"), ("D", "B")) for i in MSE_SITES])
    sites = rows(cif, "atom_site", "label_asym_id label_seq_id label_comp_id label_atom_id type_symbol")
    selenium = [site for site in sites if any(v.upper() == "SE" for v in site[-2:])]
    if sorted(selenium) != sorted((label, str(i), "MSE", "SE", "SE") for label in "CD" for i in MSE_SITES):
        raise ValueError("Recheck selenium atom identity at every modified position")
    expected = {"A": [[1, 37]], "B": [[1, 37]], "C": [[2, 130]], "D": [[4, 130]]}
    if any(chains[label]["any_positive_occupancy"] != span for label, span in expected.items()):
        raise ValueError("Recheck copy-specific residue coverage")
    return assemblies(cif, chains, LAYOUT)


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    version = release(directory / HEADER, inputs[UNIPROT], HEADER_SHA256, RELEASE_AND_BODY)
    check_article(inputs[ARTICLE])
    sequence = reference(json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys))
    cif = read_cif(inputs[PDB])
    rna, deposited = polymers(cif, sequence)
    differences = [{"label_position": i, "reference_position": i, "author_position": i,
                    "reference_monomer": "MET", "deposited_monomer": "MSE", "reason": "modified residue"}
                   for i in MSE_SITES]
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pdb": "1I6U", "revision": "1.3",
                  "method": "X-RAY DIFFRACTION", "resolution_angstrom": 2.6},
        "observation": "S8 bound to a synthetic 16S RNA fragment",
        "coordinates": "one-based inclusive", "assemblies": crystal(cif, rna, sequence),
        "rna": {"entity": "1", "label_span": [1, 37], "author_span": [1, 37], "synthetic": True,
                "taxon": None, "transcript": None, "sequence_sha256": digest(rna),
                "reported_interaction": {"site": "H21 minor groove", "source": f"PMID:{PMID}"}},
        "assayed_protein": {
            "entity": "2", "label_span": [1, 130], "reference_span": [1, 130], "author_span": [1, 130],
            "assayed_isoform": None, "matched_residues": len(sequence) - len(differences),
            "segment_sha256": digest(deposited), "differences": differences,
            "canonical_matched_residues": len(sequence), "canonical_segment_sha256": digest(sequence),
            "source_taxon": "NCBITaxon:2190", "expression_host": "NCBITaxon:562",
        },
        "protein_reference": {
            "accession": "UniProtKB:P54041", "displayed": None, "taxon": "NCBITaxon:243232",
            "release": version, "entry_version": 130, "sequence_version": 1, "length": len(sequence),
            "sequence_sha256": digest(sequence), "chain_id": "PRO_0000126540",
        },
        "source_sha256": {**DIGESTS, HEADER: HEADER_SHA256},
    }
    result = {"format_version": 1, "example": example}
    if apply:
        output = directory / "assessment.json"
        check_file(output, optional=True)
        save_once(output, encoded(result))
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--apply", action="store_true", help="save one private assessment")
    args = parser.parse_args(argv)
    payload = encoded(run(DIRECTORY, apply=args.apply))
    print(f"Verified one 1I6U example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
