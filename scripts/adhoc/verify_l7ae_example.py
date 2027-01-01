"""Verify one private box C/D RNA–L7Ae observation for #421, 2027-01-01 UTC.

Read the primary PubMed record, UniProtKB response and 1RLG revision 1.4.
Preserve the modified RNA separately from its canonical representation.
Save only the assessment on explicit request.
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

DIRECTORY = REPO_ROOT / ".temp/partner421"
UNIPROT, PDB, ARTICLE = "O29494.json", "1rlg-v1-4.cif.gz", "PMID_15130473.xml"
DIGESTS = {
    UNIPROT: "876ccd2b98986c02b94425561b82dc3b3d8ebe04716198786124074019438ae4",
    PDB: "7e2c6dd32ad84544381bd9cda335f96bda948dbb31f92f76890b08b5c70bd60c",
    ARTICLE: "9c57c0c2bd12e66915921c2e0bc2245011b1eeccca874ba3e36c40b8b7a45e94",
}
HEADER = "O29494.json.headers"
HEADER_SHA256 = "647e8d2fa0da98eb804d0ef386a48d2e16576fd86a70102524cbcc0072962da5"
RELEASE_AND_BODY = "162871371f039f42a2a5e90b9777b92bbf5a0b1b69c34a2e686fe230c9967ffa"
ANNOTATED_SHA256 = "af54da912025e448cd0f026938485b3114bf7b2e3af6493eaff44cd64b80de04"
CANONICAL_SHA256 = "bb4d51dad3faa56b1ae30ed692a879db2fc499a054bd7cb67a3d84ead21f80fd"
PROTEIN_SHA256 = "df838a0d842e57595e212a968b5910036259548731632d22ba451487f8c796e6"
PMID, DOI = "15130473", "10.1016/j.str.2004.02.033"
TITLE = ("Molecular basis of box C/D RNA-protein interactions; cocrystal structure "
         "of archaeal L7Ae and a box C/D RNA.")
LAYOUT = Layout("AB", "CD", "CD", "AB", protein_offset=0, nonpolymers={}, extras=("", ""))
MODIFIED = {3: "5BU", 5: "5BU", 21: "5BU"}
AUTHOR = {"A": "ADE", "C": "CYT", "G": "GUA", "U": "URI", "5BU": "URI"}


def digest(value: str) -> str:
    return hashlib.sha256(value.encode("ascii")).hexdigest()


def check_article(data: bytes) -> None:
    abstract = primary_abstract(data, PMID, DOI, TITLE)
    terms = ("crystal structure", "Archaeoglobus fulgidus", "L7Ae protein and a box C/D RNA",
             "box C/D RNA forms a classical kink-turn")
    if not all(term in abstract for term in terms):
        raise ValueError("Recheck the bound partners and the authors' fold assignment")


def check_chain(entry: dict) -> None:
    chains = [f for f in entry["features"] if f["type"] == "Chain"]
    if (len(chains) != 1 or chains[0]["featureId"] != "PRO_0000136789"
            or any(f["type"] == "Domain" for f in entry["features"])):
        raise ValueError("Reassess UniProtKB chain and domain annotations")
    for side, pos in (("start", 1), ("end", 119)):
        point = chains[0]["location"][side]
        if type(point["value"]) is not int or point["value"] != pos or point["modifier"] != "EXACT":
            raise ValueError("Recheck the full reference chain")


def reference(entry: dict) -> str:
    audit, sequence = entry["entryAudit"], entry["sequence"]
    names = entry["proteinDescription"]
    if (entry["primaryAccession"] != "O29494" or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 224325 or entry["genes"][0]["geneName"]["value"] != "rpl7ae"
            or names["recommendedName"]["fullName"]["value"] != "Large ribosomal subunit protein eL8"
            or not any(n["fullName"]["value"] == "50S ribosomal protein L7Ae"
                       for n in names["alternativeNames"])
            or audit["entryVersion"] != 145 or type(audit["sequenceVersion"]) is not int
            or audit["sequenceVersion"] != 1 or len(sequence["value"]) != 119 or sequence["length"] != 119
            or digest(sequence["value"]) != PROTEIN_SHA256
            or any(c["commentType"] == "ALTERNATIVE PRODUCTS" for c in entry["comments"])):
        raise ValueError("Recheck the archaeal eL8 (L7Ae) reference")
    check_chain(entry)
    links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", "1RLG")]
    expected = [("Chains", "A/B=1-119"), ("Method", "X-ray"), ("Resolution", "2.70 A")]
    if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != expected:
        raise ValueError("Recheck UniProtKB structure link")
    check_study(entry, PMID, DOI, TITLE, "X-RAY CRYSTALLOGRAPHY")
    return sequence["value"]


def align(cif: dict, sequence: str) -> None:
    expect(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform pdbx_align_begin",
           [("1", "UNP", "O29494", "2", "?", "1"), ("2", "PDB", "1RLG", "1", "?", "?")])
    refs = rows(cif, "struct_ref", "id pdbx_seq_one_letter_code")
    if sorted((key, "".join(raw.split())) for key, raw in refs) != [("1", sequence), ("2", "?")]:
        raise ValueError("Recheck the archived protein reference")
    aligned = []
    for i, author in enumerate("ABCD", 1):
        ref, end, accession = ("1", "119", "O29494") if i <= 2 else ("2", "25", "1RLG")
        aligned.append((str(i), ref, "1RLG", author, "1", end, accession, "1", end, "1", end))
    expect(cif, "struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
           "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
           "pdbx_auth_seq_align_end", aligned)
    expect(cif, "struct_ref_seq", "pdbx_seq_align_beg_ins_code pdbx_seq_align_end_ins_code "
           "pdbx_db_align_beg_ins_code pdbx_db_align_end_ins_code", [("?", "?", "?", "?")] * 4)
    if any(k.startswith("_struct_ref_seq_dif.") for k in cif):
        raise ValueError("Reassess alignment differences")


def polymers(cif: dict, sequence: str) -> tuple[str, str]:
    history = rows(cif, "pdbx_audit_revision_history",
                   "data_content_type major_revision minor_revision revision_date")
    models = [(int(a), int(b), date) for kind, a, b, date in history if kind == "Structure model"]
    if (cif["_entry.id"] != ["1RLG"] or not models or max(models) != (1, 4, "2024-02-14")
            or cif["_exptl.method"] != ["X-RAY DIFFRACTION"] or cif["_refine.ls_d_res_high"] != ["2.7"]):
        raise ValueError("Expected 1RLG revision 1.4")
    expect(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI", [("primary", PMID, DOI)])
    if [title.casefold() for title in cif["_citation.title"]] != [TITLE.casefold()]:
        raise ValueError("Recheck the primary citation")
    expect(cif, "entity", "id type src_method", [("1", "polymer", "syn"), ("2", "polymer", "man")])
    expect(cif, "entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id pdbx_host_org_ncbi_taxonomy_id",
           [("2", "2234", "511693")])
    expect(cif, "entity_poly", "entity_id type pdbx_strand_id pdbx_target_identifier nstd_monomer", [
        ("1", "polyribonucleotide", "C,D", "?", "yes"), ("2", "polypeptide(L)", "A,B", "?", "no"),
    ])
    align(cif, sequence)
    sequences = {key: ("".join(raw.split()), "".join(canonical.split()))
                for key, raw, canonical in rows(cif, "entity_poly", "entity_id pdbx_seq_one_letter_code "
                                                 "pdbx_seq_one_letter_code_can")}
    if sequences["2"] != (sequence, sequence):
        raise ValueError("Recheck both ends of the deposited protein")
    annotated, rna = sequences["1"]
    if (len(rna) != 25 or set(rna) - set("ACGU") or any(rna[i - 1] != "U" for i in MODIFIED)
            or annotated != "".join("(5BU)" if i in MODIFIED else b for i, b in enumerate(rna, 1))
            or digest(annotated) != ANNOTATED_SHA256 or digest(rna) != CANONICAL_SHA256):
        raise ValueError("Recheck deposited and canonical RNA")
    return rna, annotated


def crystal(cif: dict, rna: str, sequence: str) -> list[dict]:
    # The author scheme calls both U and 5BU URI. Use the deposited components
    # for the polymer, parent annotations and atoms, never this alias alone.
    aliases = {}
    for i, base in enumerate(rna, 1):
        mon = MODIFIED.get(i, base)
        for label in LAYOUT.rna_labels:
            aliases[label, i, mon] = AUTHOR[mon]
    chains = coverage(cif, rna, sequence, LAYOUT, rna_modifications=MODIFIED, scheme_names=aliases,
                      atom_table_absent=True)
    components = rows(cif, "chem_comp", "id type")
    if [kind for key, kind in components if key == "5BU"] != ["RNA linking"]:
        raise ValueError("Recheck the 5BU component")
    expect(cif, "pdbx_struct_mod_residue", "label_asym_id label_comp_id label_seq_id auth_asym_id "
           "auth_comp_id auth_seq_id PDB_ins_code parent_comp_id",
           [(label, mon, str(i), author, mon, str(i), "?", "U")
            for label, author in (("A", "C"), ("B", "D")) for i, mon in MODIFIED.items()])
    sites = rows(cif, "atom_site", "label_asym_id label_seq_id label_comp_id label_atom_id type_symbol")
    bromine = [site for site in sites if any(v.upper() == "BR" for v in site[-2:])]
    if sorted(bromine) != sorted((label, str(i), mon, "BR", "BR")
                                 for label in "AB" for i, mon in MODIFIED.items()):
        raise ValueError("Recheck bromine atom identity at every modified position")
    expected = {"A": [[1, 25]], "B": [[1, 25]], "C": [[7, 119]], "D": [[2, 118]]}
    if any(chains[label]["any_positive_occupancy"] != span for label, span in expected.items()):
        raise ValueError("Recheck copy-specific residue coverage")
    return assemblies(cif, chains, LAYOUT)


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    version = release(directory / HEADER, inputs[UNIPROT], HEADER_SHA256, RELEASE_AND_BODY)
    check_article(inputs[ARTICLE])
    sequence = reference(json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys))
    cif = read_cif(inputs[PDB])
    rna, annotated = polymers(cif, sequence)
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pdb": "1RLG", "revision": "1.4",
                  "method": "X-RAY DIFFRACTION", "resolution_angstrom": 2.7},
        "observation": "Synthetic box C/D RNA bound to archaeal L7Ae",
        "coordinates": "one-based inclusive", "assemblies": crystal(cif, rna, sequence),
        "rna": {"entity": "1", "label_span": [1, 25], "author_span": [1, 25], "synthetic": True,
                "taxon": None, "transcript": None,
                "reported_fold": {"name": "classical kink-turn", "source": f"PMID:{PMID}", "scope": "bound"},
                "sequence_sha256": digest(annotated), "canonical_sequence_sha256": digest(rna),
                "modified_residues": [{"label_position": i, "component": mon, "parent": "U"}
                                      for i, mon in MODIFIED.items()]},
        "assayed_protein": {
            "entity": "2", "label_span": [1, 119], "reference_span": [1, 119], "author_span": [1, 119],
            "assayed_isoform": None, "matched_residues": len(sequence), "segment_sha256": digest(sequence),
            "source_taxon": "NCBITaxon:2234", "expression_host": "NCBITaxon:511693",
        },
        "protein_reference": {
            "accession": "UniProtKB:O29494", "displayed": None, "taxon": "NCBITaxon:224325",
            "release": version, "entry_version": 145, "sequence_version": 1, "length": len(sequence),
            "sequence_sha256": digest(sequence), "chain_id": "PRO_0000136789",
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
    print(f"Verified one 1RLG example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
