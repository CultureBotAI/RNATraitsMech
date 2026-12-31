"""Verify the deposited U1A hairpin complex for #359, 2026-12-31 UTC.

Read three private pinned sources and the UniProtKB header. Produce one
sequence-free observation, preserving the construct's differences from P09012.
"""

import argparse
import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from Bio.Data.IUPACData import protein_letters_1to3

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.partner_crystal import Layout, assemblies, coverage, expect
from scripts.adhoc.partner_sources import release, snapshots
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp/partner359"
UNIPROT, PDB, ARTICLE = "P09012.json", "1urn-v1-4.cif.gz", "PMID_7984237.xml"
DIGESTS = {
    UNIPROT: "085f65c638c7dcc511da6fe17d9986d2450bd228037154b3c9269e1f36e5013b",
    PDB: "088fed15a04fd2160f20619905f877bc1b93824e8b2ff24785883c8ac88b50e7",
    ARTICLE: "5db31cf3b873cc19fd23cde5981f356caf444dd658f765b5f8d3f0605429df89",
}
HEADER = "P09012.json.headers"
HEADER_SHA256 = "fa275d1a523b207fe7075b8691eeb872e4ca71881c4cb658319a7f2ddb79be12"
RELEASE_AND_BODY = "91e8ca21ba8f0dcb9cdd7d914eefbf2616bb1c252e5ea92ef4a9dded0417c42c"
RNA_SHA256 = "83a32135ca0469dffc0e7dea82b34bc39bfa1848d1501bcac915a81648256e66"
PMID, DOI = "7984237", "10.1038/372432a0"
TITLE = ("Crystal structure at 1.92 A resolution of the RNA-binding domain of the "
         "U1A spliceosomal protein complexed with an RNA hairpin.")
LAYOUT = Layout(
    "ABC", "PQR", "DEF", "ABC", protein_offset=1,
    nonpolymers={"3": ("CL", ("G",)), "4": ("GOL", tuple("HIJK")), "5": ("HOH", tuple("LMNOPQ"))},
    extras=("L,O", "G,H,I,M,P", "J,K,N,Q"),
)
# (label position, reference monomer, deposited monomer) from struct_ref_seq_dif.
CHANGES = [(30, "TYR", "HIS"), (35, "GLN", "ARG")]


def check_article(data: bytes) -> None:
    papers = ET.fromstring(data).findall("PubmedArticle")
    if len(papers) != 1 or papers[0].findtext("MedlineCitation/PMID") != PMID:
        raise ValueError("Expected the primary PMID for 1URN")
    ids = papers[0].findall("PubmedData/ArticleIdList/ArticleId")
    for kind, value in (("doi", DOI), ("pubmed", PMID)):
        if [i.text for i in ids if i.get("IdType") == kind] != [value]:
            raise ValueError("Recheck the primary article identifiers")
    article = papers[0].find("MedlineCitation/Article")
    if article is None or article.findtext("ArticleTitle") != TITLE:
        raise ValueError("Recheck the article title")
    abstract = " ".join("".join(node.itertext()) for node in article.findall("Abstract/AbstractText"))
    if "U1A bound to a 21-nucleotide RNA hairpin" not in abstract or "1.92 A resolution" not in abstract:
        raise ValueError("Recheck the experimental pair")


def reference(entry: dict) -> str:
    audit, sequence = entry["entryAudit"], entry["sequence"]
    if (entry["primaryAccession"] != "P09012" or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 9606 or entry["genes"][0]["geneName"]["value"] != "SNRPA"
            or (audit["entryVersion"], audit["sequenceVersion"]) != (261, 3)
            or len(sequence["value"]) != 282 or sequence["length"] != 282
            or any(c["commentType"] == "ALTERNATIVE PRODUCTS" for c in entry["comments"])):
        raise ValueError("Recheck the human U1A reference and isoform annotations")
    links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", "1URN")]
    expected = [("Chains", "A/B/C=2-98"), ("Method", "X-ray"), ("Resolution", "1.92 A")]
    if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != expected:
        raise ValueError("Recheck UniProtKB structure link")
    studies = []
    for item in entry["references"]:
        citation = item["citation"]
        ids = citation.get("citationCrossReferences", [])
        if any(r["database"] == "PubMed" and r["id"] == PMID for r in ids):
            studies.append((citation["title"], item["referencePositions"],
                            [r["id"] for r in ids if r["database"] == "DOI"]))
    if studies != [(TITLE.replace("1.92 A", "1.92-A"), ["X-RAY CRYSTALLOGRAPHY"], [DOI])]:
        raise ValueError("Recheck UniProtKB study")
    return sequence["value"]


def align(cif: dict, segment: str, sequence: str) -> None:
    """Match the actual construct and reconcile every label and author alignment."""
    expect(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform",
           [("1", "UNP", "P09012", "2", "?"), ("2", "PDB", "1URN", "1", "?")])
    aligned, differences = [], []
    for i, author in enumerate(LAYOUT.protein_authors, 1):
        aligned.append((str(i), "1", "1URN", author, "1", "97", "P09012", "2", "98", "2", "98"))
        for pos, ref, observed in CHANGES:
            number = str(pos + LAYOUT.protein_offset)
            differences.append((str(i), "1URN", observed, author, str(pos), "?", "UNP",
                                "P09012", ref, number, "engineered mutation", number))
    for i, author in enumerate(LAYOUT.rna_authors, 4):
        aligned.append((str(i), "2", "1URN", author, "1", "21", "1URN", "1", "21", "1", "21"))
    expect(cif, "struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
           "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
           "pdbx_auth_seq_align_end", aligned)
    expect(cif, "struct_ref_seq_dif", "align_id pdbx_pdb_id_code mon_id pdbx_pdb_strand_id seq_num "
           "pdbx_pdb_ins_code pdbx_seq_db_name pdbx_seq_db_accession_code db_mon_id pdbx_seq_db_seq_num "
           "details pdbx_auth_seq_num", differences)
    pairs = zip(sequence[1:98], segment, strict=True)
    actual = [(i, protein_letters_1to3[a].upper(), protein_letters_1to3[b].upper())
              for i, (a, b) in enumerate(pairs, 1) if a != b]
    if actual != CHANGES:
        raise ValueError("Deposited fragment differs from the reviewed construct")


def polymers(cif: dict, sequence: str) -> tuple[str, str]:
    history = rows(cif, "pdbx_audit_revision_history",
                   "data_content_type major_revision minor_revision revision_date")
    models = [(int(a), int(b), date) for kind, a, b, date in history if kind == "Structure model"]
    if (cif["_entry.id"] != ["1URN"] or not models or max(models) != (1, 4, "2024-02-14")
            or cif["_exptl.method"] != ["X-RAY DIFFRACTION"] or cif["_refine.ls_d_res_high"] != ["1.920"]):
        raise ValueError("Expected 1URN revision 1.4")
    expect(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
           [("primary", PMID, DOI, TITLE)])
    expect(cif, "entity", "id type src_method", [
        ("1", "polymer", "syn"), ("2", "polymer", "man"), ("3", "non-polymer", "syn"),
        ("4", "non-polymer", "syn"), ("5", "water", "nat"),
    ])
    expect(cif, "entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", [("2", "9606")])
    expect(cif, "entity_poly", "entity_id type pdbx_strand_id pdbx_target_identifier", [
        ("1", "polyribonucleotide", "P,Q,R", "?"), ("2", "polypeptide(L)", "A,B,C", "?"),
    ])
    sequences = {}
    for key, raw, canonical in rows(cif, "entity_poly", "entity_id pdbx_seq_one_letter_code "
                                    "pdbx_seq_one_letter_code_can"):
        sequences[key] = "".join(raw.split())
        if sequences[key] != "".join(canonical.split()):
            raise ValueError("Reassess modified monomers")
    rna, segment = sequences["1"], sequences["2"]
    if len(rna) != 21 or hashlib.sha256(rna.encode()).hexdigest() != RNA_SHA256 or len(segment) != 97:
        raise ValueError("Recheck deposited partners")
    align(cif, segment, sequence)
    return rna, segment


def crystal(cif: dict, rna: str, segment: str) -> list[dict]:
    return assemblies(cif, coverage(cif, rna, segment, LAYOUT), LAYOUT)


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    version = release(directory / HEADER, inputs[UNIPROT], HEADER_SHA256, RELEASE_AND_BODY)
    check_article(inputs[ARTICLE])
    sequence = reference(json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys))
    cif = read_cif(inputs[PDB])
    rna, segment = polymers(cif, sequence)
    copies = crystal(cif, rna, segment)
    differences = [{"label_position": pos, "reference_position": pos + LAYOUT.protein_offset,
                    "author_position": pos + LAYOUT.protein_offset, "reference_monomer": ref,
                    "deposited_monomer": observed, "reason": "engineered mutation"}
                   for pos, ref, observed in CHANGES]
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pdb": "1URN", "revision": "1.4",
                  "method": "X-RAY DIFFRACTION", "resolution_angstrom": 1.92},
        "observation": "Synthetic RNA hairpin in complex with an engineered U1A domain",
        "coordinates": "one-based inclusive", "assemblies": copies,
        "rna": {"entity": "1", "label_span": [1, 21], "author_span": [1, 21], "synthetic": True,
                "taxon": None, "transcript": None,
                "sequence_sha256": hashlib.sha256(rna.encode()).hexdigest()},
        "assayed_protein": {
            "entity": "2", "label_span": [1, 97], "reference_span": [2, 98], "author_span": [2, 98],
            "assayed_isoform": None, "matched_residues": len(segment) - len(differences),
            "segment_sha256": hashlib.sha256(segment.encode()).hexdigest(), "differences": differences,
        },
        "protein_reference": {
            "accession": "UniProtKB:P09012", "displayed": None, "taxon": "NCBITaxon:9606",
            "release": version, "entry_version": 261, "sequence_version": 3, "length": len(sequence),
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
    print(f"Verified one 1URN example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
