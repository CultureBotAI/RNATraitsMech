"""Check one human PUM1–RNA deposit for #368, 2026-12-31 UTC.

Read three pinned sources and the UniProtKB header. Produce one private
observation with reference annotations, separate from the structure study.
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

DIRECTORY = REPO_ROOT / ".temp/partner368"
UNIPROT, PDB, ARTICLE = "Q14671.json", "1m8y-v1-3.cif.gz", "PMID_12202039.xml"
DIGESTS = {
    UNIPROT: "01c589f4ea932c6c17f1291f0a08c8b2b77d354bb0106d6d181db0106678ef3e",
    PDB: "69fa93baaf6a1d3a63fc9f579ec5fa438473e79e9f998b54922d3b7540e23e41",
    ARTICLE: "8d9151ae289d73597e7cdd259191117d0e2c6085af8c9ccdfffa574028f922f5",
}
HEADER = "Q14671.json.headers"
HEADER_SHA256 = "9ec26f9fcc754be52ad433063604f599dad1c417cb8e3ecd2b1575b70d4077d5"
RELEASE_AND_BODY = "f893b714cf66f8d469f99a9ad32bf54d903b2696103f7517016babae997ecb61"
RNA_SHA256 = "a641dc832a5330a5813f2541bfb4812750ae3cbb415efe25835e798580e961a7"
PMID, DOI = "12202039", "10.1016/s0092-8674(02)00873-5"
TITLE = "Modular recognition of RNA by a human pumilio-homology domain."
POSITIONS = ("X-RAY CRYSTALLOGRAPHY IN COMPLEX WITH RNA", "MUTAGENESIS OF 1043-ASN-TYR-1044 AND GLN-1047")
LAYOUT = Layout(
    "AB", "CD", "CD", "AB", protein_offset=827, rna_offset=10,
    nonpolymers={"3": ("HOH", tuple("EFGH"))}, extras=("E,G", "F,H"),
)
RNA_NAMES = {"A": "ADE", "U": "URI", "G": "GUA", "C": "CYT"}
# Exact exceptions in auth_mon_id, all with incomplete side chains (#372).
PARTIAL = {("C", 341, "TYR"): "ALA", ("D", 341, "TYR"): "ALA", ("D", 342, "MET"): "ALA"}
REPEAT_EVIDENCE = (
    ("ECO:0000255", "PROSITE-ProRule", "PRU00317"),
    ("ECO:0000269", "PubMed", "21397187"),
)
# UniProtKB gives individual inclusive intervals. The eighth is longer
# and separated from the seventh by three residues.
FEATURES = (
    ("Domain", "PUM-HD", 828, 1168, (("ECO:0000255", "PROSITE-ProRule", "PRU00318"),)),
    ("Repeat", "Pumilio 1", 848, 883, REPEAT_EVIDENCE),
    ("Repeat", "Pumilio 2", 884, 919, REPEAT_EVIDENCE),
    ("Repeat", "Pumilio 3", 920, 955, REPEAT_EVIDENCE),
    ("Repeat", "Pumilio 4", 956, 991, REPEAT_EVIDENCE),
    ("Repeat", "Pumilio 5", 992, 1027, REPEAT_EVIDENCE),
    ("Repeat", "Pumilio 6", 1028, 1063, REPEAT_EVIDENCE),
    ("Repeat", "Pumilio 7", 1064, 1099, REPEAT_EVIDENCE),
    ("Repeat", "Pumilio 8", 1103, 1142, REPEAT_EVIDENCE),
)


def check_repeats(entry: dict, span: list[int]) -> list[dict]:
    """Match all overlapping domains and repeats, retaining each evidence attribution."""
    if span != [828, 1176] or any(type(x) is not int for x in span):
        raise ValueError("Reassess PUM1 reference span")
    observed = []
    for feature in entry["features"]:
        if feature["type"] not in ("Domain", "Repeat"):
            continue
        start, end = (feature["location"][key] for key in ("start", "end"))
        left, right = start["value"], end["value"]
        if (start["modifier"] != "EXACT" or end["modifier"] != "EXACT"
                or type(left) is not int or type(right) is not int or not 1 <= left <= right <= 1186):
            raise ValueError("Recheck the domain or repeat interval")
        if left <= span[1] and right >= span[0]:
            evidence = tuple(sorted((e["evidenceCode"], e["source"], e["id"])
                                    for e in feature.get("evidences", [])))
            observed.append((feature["type"], feature["description"], left, right, evidence))
    observed.sort(key=lambda row: row[2])
    if tuple(observed) != FEATURES:
        raise ValueError("Reassess PUM1 domain, repeats or evidence sources")
    return [{"type": kind, "description": name, "reference_span": [left, right],
             "evidences": [{"evidenceCode": code, "source": source, "id": identifier}
                           for code, source, identifier in evidence]}
            for kind, name, left, right, evidence in observed]


def check_article(data: bytes) -> None:
    abstract = primary_abstract(data, PMID, DOI, TITLE)
    if "Pumilio1, bound to a high-affinity RNA ligand" not in abstract or "eight repeats" not in abstract:
        raise ValueError("Recheck the experimental pair and repeats")


def checked_reference(entry: dict, pdb: str, resolution: str, pmid: str, doi: str, title: str,
                      positions: tuple[str, ...]) -> str:
    audit, sequence = entry["entryAudit"], entry["sequence"]
    displayed = [iso["isoformIds"] for comment in entry["comments"]
                 if comment["commentType"] == "ALTERNATIVE PRODUCTS"
                 for iso in comment["isoforms"] if iso["isoformSequenceStatus"] == "Displayed"]
    if (entry["primaryAccession"] != "Q14671" or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 9606 or entry["genes"][0]["geneName"]["value"] != "PUM1"
            or (audit["entryVersion"], audit["sequenceVersion"]) != (213, 3)
            or len(sequence["value"]) != 1186 or sequence["length"] != 1186 or displayed != [["Q14671-1"]]):
        raise ValueError("Recheck the human PUM1 reference and displayed isoform")
    links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", pdb)]
    expected = [("Chains", "A/B=828-1176"), ("Method", "X-ray"), ("Resolution", resolution)]
    if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != expected:
        raise ValueError("Recheck UniProtKB structure link")
    check_study(entry, pmid, doi, title, *positions)
    return sequence["value"]


def reference(entry: dict) -> str:
    return checked_reference(entry, "1M8Y", "2.60 A", PMID, DOI, TITLE, POSITIONS)


def align(cif: dict, deposited: str, sequence: str) -> None:
    """The reference field runs to 1186. Only 828–1176 belong to the deposit."""
    refs = rows(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform "
                "pdbx_align_begin pdbx_seq_one_letter_code")
    normalized = sorted((*row[:-1], "".join(row[-1].split())) for row in refs)
    if normalized != [("1", "UNP", "Q14671", "2", "?", "828", sequence[827:]),
                      ("2", "PDB", "1M8Y", "1", "?", "?", "?")]:
        raise ValueError("Recheck the full 1M8Y reference field")
    aligned = []
    for i, author in enumerate(LAYOUT.protein_authors, 1):
        aligned.append((str(i), "1", "1M8Y", author, "1", "349", "Q14671", "828", "1176", "828", "1176"))
    for i, author in enumerate(LAYOUT.rna_authors, 3):
        aligned.append((str(i), "2", "1M8Y", author, "1", "10", "1M8Y", "11", "20", "11", "20"))
    expect(cif, "struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
           "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
           "pdbx_auth_seq_align_end", aligned)
    if deposited != sequence[827:1176] or any(k.startswith("_struct_ref_seq_dif.") for k in cif):
        raise ValueError("Recheck the 349 deposited residues against Q14671")


def polymers(cif: dict, sequence: str) -> tuple[str, str]:
    history = rows(cif, "pdbx_audit_revision_history",
                   "data_content_type major_revision minor_revision revision_date")
    models = [(int(a), int(b), date) for kind, a, b, date in history if kind == "Structure model"]
    if (cif["_entry.id"] != ["1M8Y"] or not models or max(models) != (1, 3, "2024-02-14")
            or cif["_exptl.method"] != ["X-RAY DIFFRACTION"] or cif["_refine.ls_d_res_high"] != ["2.60"]):
        raise ValueError("Expected 1M8Y revision 1.3")
    citations = rows(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title")
    primary = [(p, d.lower(), t) for key, p, d, t in citations if key == "primary"]
    if primary != [(PMID, DOI, TITLE.rstrip(".").upper())]:
        raise ValueError("Recheck the primary citation")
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
    if len(rna) != 10 or hashlib.sha256(rna.encode()).hexdigest() != RNA_SHA256 or len(deposited) != 349:
        raise ValueError("Recheck deposited partners")
    align(cif, deposited, sequence)
    return rna, deposited


def crystal(cif: dict, rna: str, deposited: str) -> list[dict]:
    scheme = {(chain, i, base): RNA_NAMES[base] for chain in LAYOUT.rna_labels
              for i, base in enumerate(rna, 1)}
    chains = coverage(cif, rna, deposited, LAYOUT, scheme_names={**scheme, **PARTIAL})
    # Resolve only the scope of the name discrepancy, not its cause. For
    # these three residues the model contains just the backbone and CB.
    modeled = list(rows(cif, "atom_site", "label_asym_id label_seq_id label_atom_id"))
    missing = list(rows(cif, "pdbx_unobs_or_zero_occ_atoms", "label_asym_id label_seq_id label_atom_id"))
    absent = {"TYR": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}, "MET": {"CG", "SD", "CE"}}
    # Match coverage's numeric label positions, including zero-padded values.
    for chain, pos, mon in PARTIAL:
        seen = {atom for c, i, atom in modeled if c == chain and int(i) == pos}
        unobserved = {atom for c, i, atom in missing if c == chain and int(i) == pos}
        if seen != {"N", "CA", "C", "O", "CB"} or unobserved != absent[mon]:
            raise ValueError("Reassess the partial side chains and differing author names")
    return assemblies(cif, chains, LAYOUT)


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    version = release(directory / HEADER, inputs[UNIPROT], HEADER_SHA256, RELEASE_AND_BODY)
    check_article(inputs[ARTICLE])
    entry = json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys)
    sequence = reference(entry)
    cif = read_cif(inputs[PDB])
    rna, deposited = polymers(cif, sequence)
    copies = crystal(cif, rna, deposited)
    span = [828, 1176]
    discrepancies = [
        {"label_chain": chain, "label_position": pos, "author_position": pos + LAYOUT.protein_offset,
         "deposited_monomer": mon, "scheme_author_monomer": author, "interpretation": "unresolved"}
        for (chain, pos, mon), author in PARTIAL.items()
    ]
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pdb": "1M8Y", "revision": "1.3",
                  "method": "X-RAY DIFFRACTION", "resolution_angstrom": 2.6},
        "observation": "Synthetic RNA in complex with the Pumilio homology domain of human PUM1",
        "coordinates": "one-based inclusive", "assemblies": copies,
        "rna": {"entity": "1", "label_span": [1, 10], "author_span": [11, 20], "synthetic": True,
                "taxon": None, "transcript": None,
                "sequence_sha256": hashlib.sha256(rna.encode()).hexdigest()},
        "assayed_protein": {
            "entity": "2", "label_span": [1, 349], "reference_span": span, "author_span": [828, 1176],
            "assayed_isoform": None, "matched_residues": len(deposited),
            "segment_sha256": hashlib.sha256(deposited.encode()).hexdigest(),
            "scheme_discrepancies": discrepancies,
        },
        "protein_reference": {
            "accession": "UniProtKB:Q14671", "displayed": "Q14671-1", "taxon": "NCBITaxon:9606",
            "release": version, "entry_version": 213, "sequence_version": 3, "length": len(sequence),
            "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            "features": check_repeats(entry, span),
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
    print(f"Verified one 1M8Y example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
