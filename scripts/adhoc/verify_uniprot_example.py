"""Check a private UniProtKB to RNA example for #213, 2026-12-29 UTC.

Read three digest-pinned files. Emit reference segments, checksums and evidence
identifiers for one deposited complex. Keep sequences in the private sources.
"""

import argparse
import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from Bio.Data.IUPACData import protein_letters_1to3

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_sam_ii_family import check_file, check_workspace

DIRECTORY = REPO_ROOT / ".temp/uniprot"
UNIPROT, PDB, ARTICLE = "Q9NWB1.json", "2err-v1-4.cif.gz", "PMID_16362037.xml"
# Release header of this exact JSON response. Entry and sequence versions differ.
RELEASE = "2026_04"
DIGESTS = {
    UNIPROT: "894197503aec73f84ee8cdfcd42a37bd36454b291631f6a84ad2154d558b8167",
    PDB: "bc4ffe8133fb387ffe98ba4e4d0a88ff3a88e6eb6017f2becee92db4d1b58139",
    ARTICLE: "0a24c57afdefb6eca4cd64e20d64b944ef43a600bd37fc7c5e3415f68a446bcf",
}
PMID, DOI = "16362037", "10.1038/sj.emboj.7600918"


def unique_keys(pairs: list[tuple]) -> dict:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Repeated UniProtKB JSON key")
    return result


def displayed_reference(entry: dict) -> str:
    """Validate the versioned human RBFOX1 reference independently of any experiment."""
    audit = entry["entryAudit"]
    sequence = entry["sequence"]["value"]
    if (entry["primaryAccession"] != "Q9NWB1" or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 9606 or entry["genes"][0]["geneName"]["value"] != "RBFOX1"
            or (audit["entryVersion"], audit["sequenceVersion"]) != (200, 2)
            or len(sequence) != 397 or entry["sequence"]["length"] != 397):
        raise ValueError("Recheck human RBFOX1 reference")
    displayed = [
        iso["isoformIds"] for note in entry["comments"] if note["commentType"] == "ALTERNATIVE PRODUCTS"
        for iso in note["isoforms"] if iso["isoformSequenceStatus"] == "Displayed"
    ]
    if displayed != [["Q9NWB1-1"]]:
        raise ValueError("Check the displayed reference sequence")
    return sequence


def reference(entry: dict) -> str:
    sequence = displayed_reference(entry)
    links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", "2ERR")]
    if len(links) != 1:
        raise ValueError("Expected a single 2ERR link")
    for key, expected in (("Chains", "A=109-196"), ("Method", "NMR")):
        if [p["value"] for p in links[0]["properties"] if p["key"] == key] != [expected]:
            raise ValueError("Check UniProt PDB chain or method")
    studies = []
    for item in entry["references"]:
        refs = item["citation"].get("citationCrossReferences", [])
        if any(r["database"] == "PubMed" and r["id"] == PMID for r in refs):
            studies.append(item)
            if [r["id"] for r in refs if r["database"] == "DOI"] != [DOI]:
                raise ValueError("Unexpected UniProt DOI")
    locator = "STRUCTURE BY NMR OF 109-196 IN COMPLEX WITH RNA"
    if len(studies) != 1 or locator not in studies[0]["referencePositions"]:
        raise ValueError("Missing primary structure evidence in UniProt")
    return sequence


def citation(xml: bytes, rna: str) -> None:
    """Match the top-level article only. Its bibliography contains many other identifiers."""
    root = ET.fromstring(xml)
    papers = root.findall("PubmedArticle")
    if len(papers) != 1 or papers[0].findtext("MedlineCitation/PMID") != PMID:
        raise ValueError("Expected a single primary PMID")
    ids = papers[0].findall("PubmedData/ArticleIdList/ArticleId")
    for kind, value in (("doi", DOI), ("pubmed", PMID)):
        if [i.text for i in ids if i.get("IdType") == kind] != [value]:
            raise ValueError("Check primary article identifiers")
    abstract = papers[0].findall("MedlineCitation/Article/Abstract/AbstractText")
    text = " ".join("".join(p.itertext()) for p in abstract)
    if f"solution structure of the Fox-1 RNA binding domain (RBD) in complex with {rna}." not in text:
        raise ValueError("Reassess the experimental RNA in the primary abstract")


def complex_chains(cif: dict, sequence: str) -> tuple[str, str]:
    versions = rows(cif, "pdbx_audit_revision_history",
                    "data_content_type major_revision minor_revision revision_date")
    released = [(int(a), int(b), date) for kind, a, b, date in versions if kind == "Structure model"]
    if len({(a, b) for a, b, _ in released}) != len(released):
        raise ValueError("Duplicate 2ERR structure revision")
    if (cif["_entry.id"] != ["2ERR"] or not released or max(released) != (1, 4, "2024-05-22")
            or cif["_exptl.method"] != ["SOLUTION NMR"]):
        raise ValueError("Expected 2ERR 1.4 solution NMR")
    papers = rows(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI")
    if [(p, d) for key, p, d in papers if key == "primary"] != [(PMID, DOI)]:
        raise ValueError("Check PDB citation")
    if list(rows(cif, "entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id")) != [("2", "9606")]:
        raise ValueError("Check protein source taxon")
    if list(rows(cif, "entity", "id src_method")) != [("1", "syn"), ("2", "man")]:
        raise ValueError("Check synthetic RNA and expressed protein")
    source = rows(cif, "pdbx_entity_src_syn",
                  "entity_id organism_scientific organism_common_name ncbi_taxonomy_id details")
    # The note is about natural occurrence. The deposited RNA is synthetic.
    if (list(source) != [("1", "?", "?", "?", "This sequence occurs naturally in humans.")]
            or cif["_entity_poly.pdbx_target_identifier"] != ["?", "?"]
            or any(key.startswith("_entity_src_nat.") for key in cif)):
        raise ValueError("Reassess the RNA source or target identifier")
    raw = cif["_entity_poly.pdbx_seq_one_letter_code"]
    canonical = cif["_entity_poly.pdbx_seq_one_letter_code_can"]
    if ["".join(s.split()) for s in raw] != ["".join(s.split()) for s in canonical]:
        raise ValueError("Check chemical modifications before comparing canonical sequences")
    polymers = rows(cif, "entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code_can")
    chains = [(e, kind, author, "".join(seq.split())) for e, kind, author, seq in polymers]
    if [(e, kind, author) for e, kind, author, _ in chains] != [
        ("1", "polyribonucleotide", "B"), ("2", "polypeptide(L)", "A")
    ]:
        raise ValueError("Check polymer roles")
    rna, protein = chains[0][3], chains[1][3]
    if len(rna) != 7 or len(protein) != 109 or protein[21:] != sequence[108:196]:
        raise ValueError(f"Recheck sequence correspondence for lengths {len(rna)}, {len(protein)}")
    refs = rows(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform")
    if sorted(refs) != [("1", "UNP", "Q9NWB1", "2", "?"), ("2", "PDB", "2ERR", "1", "?")]:
        raise ValueError("Check PDB reference")
    align = rows(cif, "struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id "
                 "seq_align_beg seq_align_end pdbx_db_accession db_align_beg db_align_end")
    if sorted(align) != [
        ("1", "1", "2ERR", "A", "22", "109", "Q9NWB1", "109", "196"),
        ("2", "2", "2ERR", "B", "1", "7", "2ERR", "197", "203"),
    ]:
        raise ValueError("Check aligned fragment and chain namespace")
    differences = rows(cif, "struct_ref_seq_dif", "align_id pdbx_pdb_strand_id seq_num details")
    if list(differences) != [("1", "A", str(i), "expression tag") for i in range(1, 22)]:
        raise ValueError("Check tag and any new differences")
    return rna, protein[21:]


def check_models(cif: dict, rna: str, segment: str) -> None:
    """Compare each distinct residue identifier and both component names in every conformer."""
    sites = rows(cif, "atom_site", "pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id "
                 "label_seq_id auth_seq_id pdbx_PDB_ins_code label_comp_id auth_comp_id")
    expected = set()
    for m in range(1, 31):
        for pos, base in enumerate(rna, 1):
            expected.add((str(m), "1", "A", "B", str(pos), str(pos + 196), "?", base, base))
        for pos, residue in enumerate(segment, 22):
            name = protein_letters_1to3[residue].upper()
            expected.add((str(m), "2", "B", "A", str(pos), str(pos + 87), "?", name, name))
    if set(sites) != expected:
        raise ValueError("Check both chains in every conformer")


def run(directory: Path, *, apply: bool = False) -> dict:
    check_workspace(directory)
    inputs = {}
    for name, expected in DIGESTS.items():
        path = directory / name
        check_file(path)
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Check SHA-256 of {name}")
        inputs[name] = data
    entry = json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys)
    seq = reference(entry)
    cif = read_cif(inputs[PDB])
    rna, segment = complex_chains(cif, seq)
    check_models(cif, rna, segment)
    citation(inputs[ARTICLE], rna)
    result = {
        "reference": {
            "accession": "UniProtKB:Q9NWB1", "release": RELEASE, "entry_version": 200,
            "sequence_version": 2, "displayed": "Q9NWB1-1", "length": len(seq),
            "sequence_sha256": hashlib.sha256(seq.encode("ascii")).hexdigest(), "taxon": "NCBITaxon:9606",
        },
        "study": {"pmid": PMID, "doi": DOI, "pdb": "2ERR", "revision": "1.4", "nmr_models": 30},
        "protein": {
            "entity": "2", "author_chain": "A", "label_chain": "B", "reference_span": [109, 196],
            "label_span": [22, 109], "author_span": [109, 196], "excluded_tag_label_span": [1, 21],
            "matched_residues": len(segment), "segment_sha256": hashlib.sha256(segment.encode()).hexdigest(),
            "assayed_isoform": None,
        },
        "rna": {
            "entity": "1", "author_chain": "B", "label_chain": "A", "label_span": [1, 7],
            "author_span": [197, 203], "synthetic": True, "transcript": None,
            "sequence_sha256": hashlib.sha256(rna.encode()).hexdigest(),
        },
        "observation": "RNA in a complex with the Fox-1 binding domain",
        "coordinates": "one-based inclusive", "source_sha256": DIGESTS.copy(),
    }
    if apply:
        output = directory / "assessment.json"
        check_file(output, optional=True)
        save_once(output, (json.dumps(result, indent=2, sort_keys=True) + "\n").encode())
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--apply", action="store_true", help="save one private result")
    args = parser.parse_args(argv)
    print(json.dumps(run(DIRECTORY, apply=args.apply), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
