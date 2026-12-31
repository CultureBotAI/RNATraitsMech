"""Verify the two 1EC6 complexes as one private observation for #362, 2026-12-31 UTC.

Read the pinned PubMed, UniProtKB and wwPDB files and the release header.
Save only the assessment when requested. Leave the extra residue unmapped.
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

DIRECTORY = REPO_ROOT / ".temp/partner362"
UNIPROT, PDB, ARTICLE = "Q9UNW9.json", "1ec6-v1-4.cif.gz", "PMID_10676814.xml"
DIGESTS = {
    UNIPROT: "4a60998d788e6a4158064da71db32e84323bff70d1422a37d3a0ca144c6eb497",
    PDB: "3cfb95110a955b58e58184af4382b835c32935bdd56bfab8418e04a6828c4067",
    ARTICLE: "0a53eb0038b07d3b1d3eadadab5e3d0ce228414b2384002422358334707d5528",
}
HEADER = "Q9UNW9.json.headers"
HEADER_SHA256 = "2a2ccfbdf0ec36a13697680e09fbe9a71059f5b281695c51523ed03c640a3c47"
RELEASE_AND_BODY = "58f23a9972481a643b6092977ca940cd1a1368a88daa01da98f6fb8bc60d8642"
RNA_SHA256 = "86ecb76417b919a31517a8e393f222493cb3e305f546ac9b64371d7ac4a5908c"
PMID, DOI = "10676814", "10.1016/s0092-8674(00)80668-6"
TITLE = ("Sequence-specific RNA binding by a Nova KH domain: implications for "
         "paraneoplastic disease and the fragile X syndrome.")
# Assembly order reverses the RNA chains relative to entity_poly and struct_ref_seq.
LAYOUT = Layout(
    "BA", "DC", "CD", "AB", protein_offset=3,
    nonpolymers={"3": ("HOH", tuple("EFGH"))}, extras=("F,G", "E,H"),
)


def check_article(data: bytes) -> None:
    abstract = primary_abstract(data, PMID, DOI, TITLE)
    if not all(term in abstract for term in ("KH3", "Nova-2 bound to a stem loop RNA", "2.4 A resolution")):
        raise ValueError("Recheck the experimental pair")


def reference(entry: dict) -> str:
    audit, sequence = entry["entryAudit"], entry["sequence"]
    if (entry["primaryAccession"] != "Q9UNW9" or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 9606 or entry["genes"][0]["geneName"]["value"] != "NOVA2"
            or (audit["entryVersion"], audit["sequenceVersion"]) != (174, 1)
            or len(sequence["value"]) != 492 or sequence["length"] != 492
            or any(c["commentType"] == "ALTERNATIVE PRODUCTS" for c in entry["comments"])):
        raise ValueError("Recheck the human Nova-2 reference and isoform annotations")
    links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", "1EC6")]
    expected = [("Chains", "A/B=406-491"), ("Method", "X-ray"), ("Resolution", "2.40 A")]
    if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != expected:
        raise ValueError("Recheck UniProtKB structure link")
    check_study(entry, PMID, DOI, TITLE, "X-RAY CRYSTALLOGRAPHY IN COMPLEX WITH RNA")
    return sequence["value"]


def align(cif: dict, deposited: str, sequence: str) -> None:
    """Reconcile the full deposit and the shorter reference interval independently."""
    expect(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform",
           [("1", "UNP", "Q9UNW9", "2", "?"), ("2", "PDB", "1EC6", "1", "?")])
    aligned, differences = [], []
    for i, author in enumerate("AB", 1):
        aligned.append((str(i), "1", "1EC6", author, "1", "87", "Q9UNW9", "406", "491", "4", "90"))
        differences.append((str(i), "1EC6", "MET", author, "1", "?", "UNP", "Q9UNW9",
                            "ALA", "377", "cloning artifact", "4"))
    for i, author in enumerate("CD", 3):
        aligned.append((str(i), "2", "1EC6", author, "1", "20", "1EC6", "1", "20", "1", "20"))
    expect(cif, "struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
           "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
           "pdbx_auth_seq_align_end", aligned)
    expect(cif, "struct_ref_seq_dif", "align_id pdbx_pdb_id_code mon_id pdbx_pdb_strand_id seq_num "
           "pdbx_pdb_ins_code pdbx_seq_db_name pdbx_seq_db_accession_code db_mon_id pdbx_seq_db_seq_num "
           "details pdbx_auth_seq_num", differences)
    # The reported ALA 377 falls outside 406–491 and disagrees with Q9UNW9 v1 (#367).
    # Never use that number as a sequence offset or quietly map label 1 to 405.
    if sequence[376] != "G" or deposited[:1] != "M" or deposited[1:] != sequence[405:491]:
        raise ValueError("Recheck the cloning artifact and the 86 aligned residues")


def polymers(cif: dict, sequence: str) -> tuple[str, str]:
    history = rows(cif, "pdbx_audit_revision_history",
                   "data_content_type major_revision minor_revision revision_date")
    models = [(int(a), int(b), date) for kind, a, b, date in history if kind == "Structure model"]
    if (cif["_entry.id"] != ["1EC6"] or not models or max(models) != (1, 4, "2024-02-07")
            or cif["_exptl.method"] != ["X-RAY DIFFRACTION"] or cif["_refine.ls_d_res_high"] != ["2.40"]):
        raise ValueError("Expected 1EC6 revision 1.4")
    expect(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
           [("primary", PMID, DOI.upper(), TITLE)])
    expect(cif, "entity", "id type src_method", [
        ("1", "polymer", "syn"), ("2", "polymer", "man"), ("3", "water", "nat"),
    ])
    expect(cif, "entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", [("2", "9606")])
    expect(cif, "entity_poly", "entity_id type pdbx_strand_id pdbx_target_identifier", [
        ("1", "polyribonucleotide", "C,D", "?"), ("2", "polypeptide(L)", "A,B", "?"),
    ])
    sequences = {}
    for key, raw, canonical in rows(cif, "entity_poly", "entity_id pdbx_seq_one_letter_code "
                                    "pdbx_seq_one_letter_code_can"):
        sequences[key] = "".join(raw.split())
        if sequences[key] != "".join(canonical.split()):
            raise ValueError("Reassess modified monomers")
    rna, deposited = sequences["1"], sequences["2"]
    if len(rna) != 20 or hashlib.sha256(rna.encode()).hexdigest() != RNA_SHA256 or len(deposited) != 87:
        raise ValueError("Recheck deposited partners")
    align(cif, deposited, sequence)
    return rna, deposited


def crystal(cif: dict, rna: str, deposited: str) -> list[dict]:
    return assemblies(cif, coverage(cif, rna, deposited, LAYOUT), LAYOUT)


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    version = release(directory / HEADER, inputs[UNIPROT], HEADER_SHA256, RELEASE_AND_BODY)
    check_article(inputs[ARTICLE])
    sequence = reference(json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys))
    cif = read_cif(inputs[PDB])
    rna, deposited = polymers(cif, sequence)
    copies = crystal(cif, rna, deposited)
    segment = deposited[1:]
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pdb": "1EC6", "revision": "1.4",
                  "method": "X-RAY DIFFRACTION", "resolution_angstrom": 2.4},
        "observation": "Synthetic RNA hairpin in complex with the Nova-2 KH3 fragment",
        "coordinates": "one-based inclusive", "assemblies": copies,
        "rna": {"entity": "1", "label_span": [1, 20], "author_span": [1, 20], "synthetic": True,
                "taxon": None, "transcript": None,
                "sequence_sha256": hashlib.sha256(rna.encode()).hexdigest()},
        "assayed_protein": {
            "entity": "2", "label_span": [2, 87], "reference_span": [406, 491], "author_span": [5, 90],
            "assayed_isoform": None, "matched_residues": len(segment),
            "segment_sha256": hashlib.sha256(segment.encode()).hexdigest(),
            "deposited_label_span": [1, 87], "deposited_author_span": [4, 90],
            "deposited_sha256": hashlib.sha256(deposited.encode()).hexdigest(),
            "excluded_residue": {
                "label_position": 1, "author_position": 4, "deposited_monomer": "MET",
                "reason": "cloning artifact", "reference_position": None, "reference_status": "unresolved",
                "reported_reference_position": 377, "reported_reference_monomer": "ALA",
            },
        },
        "protein_reference": {
            "accession": "UniProtKB:Q9UNW9", "displayed": None, "taxon": "NCBITaxon:9606",
            "release": version, "entry_version": 174, "sequence_version": 1, "length": len(sequence),
            "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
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
    print(f"Verified one 1EC6 example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
