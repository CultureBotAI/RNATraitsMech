"""Audit 1CVJ against UniProt and a primary abstract for #328, 2026-12-31 UTC.

Read three private snapshots and a header sidecar. Emit one sequence-free
observation. Resolve author chains and archive labels in pairs.
"""

import argparse
import hashlib
import json
from pathlib import Path

import yaml

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import partner_crystal
from scripts.adhoc.partner_crystal import Layout, expect
from scripts.adhoc.partner_sources import release, snapshots
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp/partner328"
UNIPROT, PDB, ARTICLE = "P11940.json", "1cvj-v2-0.cif.gz", "PMID_10499800.md"
DIGESTS = {
    UNIPROT: "d31e4a5c11cb2403aa10179e94f5a2046807c000a42b8cfc6cd00dc7a6b0e89e",
    PDB: "b03cd05ba12a194bfab9bb52db161e29152b53d491938f2b18b3acea229a0d3c",
    ARTICLE: "2dbed4c06a5395680412745c430362b60bf5e8cb06edbb3e0cfec0375ba730ad",
}
HEADER = "P11940.json.headers"
HEADER_SHA256 = "519de91ecac4e73807ec899ce2824c0143ec4e377b219d576a20511215e35aa7"
# Selected response line including its original CRLF followed by the exact JSON.
RELEASE_AND_BODY = "a64e5ff69d7bc097374664c50dc74c833dab85e10640852b4d4247627882c739"
RNA_MONOMER = "A"
PMID, DOI = "10499800", "10.1016/s0092-8674(00)81517-2"
TITLE = "Recognition of polyadenylate RNA by the poly(A)-binding protein."
RNA_LABELS, RNA_AUTHORS = "ABCDEFGH", "MNOPQRST"
PROTEIN_LABELS, PROTEIN_AUTHORS = "IJKLMNOP", "ABCDEFGH"
AMP_LABELS = "UQRVSWTX"
WATER_LABELS = ("DA", "Y,EA", "Z,FA", "AA,GA", "BA,HA", "IA", "JA", "CA,KA")


def check_article(data: bytes) -> None:
    start, header, body = data.decode().split("---", 2)
    meta = yaml.safe_load(header)
    if (start or meta["extractor_version"] != 1
            or meta["reference_id"] != "PMID:" + PMID or meta["doi"].lower() != DOI
            or meta["title"] != TITLE or meta["content_type"] != "abstract_only"):
        raise ValueError("Recheck the primary abstract")
    content = body.partition("## Content\n")[2]
    for phrase in ("cocrystal structure of human poly(A)-binding protein", "RRM1/2", "polyadenylate RNA"):
        if phrase not in content:
            raise ValueError("Recheck the experimental complex")


def reference(entry: dict) -> str:
    audit = entry["entryAudit"]
    sequence = entry["sequence"]["value"]
    displayed = [iso["isoformIds"] for note in entry["comments"]
                 if note["commentType"] == "ALTERNATIVE PRODUCTS"
                 for iso in note["isoforms"] if iso["isoformSequenceStatus"] == "Displayed"]
    if (entry["primaryAccession"] != "P11940" or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 9606 or entry["genes"][0]["geneName"]["value"] != "PABPC1"
            or (audit["entryVersion"], audit["sequenceVersion"]) != (274, 2)
            or len(sequence) != 636 or entry["sequence"]["length"] != 636 or displayed != [["P11940-1"]]):
        raise ValueError("Recheck the displayed PABPC1 reference")
    links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", "1CVJ")]
    properties = [("Chains", "A/B/C/D/E/F/G/H=1-190"), ("Method", "X-ray"), ("Resolution", "2.60 A")]
    if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != properties:
        raise ValueError("Recheck the UniProtKB structure link")
    studies = []
    for item in entry["references"]:
        paper = item["citation"]
        ids = paper.get("citationCrossReferences", [])
        if any(r["database"] == "PubMed" and r["id"] == PMID for r in ids):
            studies.append((paper["title"], item["referencePositions"],
                            [r["id"].lower() for r in ids if r["database"] == "DOI"]))
    if studies != [(TITLE, ["X-RAY CRYSTALLOGRAPHY"], [DOI])]:
        raise ValueError("Recheck the UniProtKB primary citation")
    return sequence


def polymers(cif: dict, sequence: str) -> tuple[str, str]:
    versions = rows(cif, "pdbx_audit_revision_history",
                    "data_content_type major_revision minor_revision revision_date")
    released = [(int(a), int(b), date) for kind, a, b, date in versions if kind == "Structure model"]
    if (cif["_entry.id"] != ["1CVJ"] or not released or max(released) != (2, 0, "2024-05-29")
            or cif["_exptl.method"] != ["X-RAY DIFFRACTION"] or cif["_refine.ls_d_res_high"] != ["2.6"]):
        raise ValueError("Expected 1CVJ revision 2.0 at 2.6 angstroms")
    citations = rows(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title")
    if [(p, d.lower(), t) for key, p, d, t in citations if key == "primary"] != [(PMID, DOI, TITLE)]:
        raise ValueError("Recheck the structure's primary article")
    expect(cif, "entity", "id type src_method", [
        ("1", "polymer", "syn"), ("2", "polymer", "man"), ("3", "non-polymer", "syn"), ("4", "water", "nat")
    ])
    expect(cif, "entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", [("2", "9606")])
    expect(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform",
           [("1", "UNP", "P11940", "2", "?"), ("2", "PDB", "1CVJ", "1", "?")])
    if any(key.startswith("_struct_ref_seq_dif.") for key in cif):
        raise ValueError("Reassess sequence differences")
    chains = rows(cif, "entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
                  "pdbx_seq_one_letter_code_can pdbx_target_identifier")
    sequences = []
    for entity, kind, authors, raw, canonical, target in sorted(chains):
        seq = "".join(raw.split())
        if target != "?" or seq != "".join(canonical.split()):
            raise ValueError("Reassess the target and modifications")
        sequences.append((entity, kind, authors, seq))
    if (len(sequences) != 2
            or sequences[0][:3] != ("1", "polyribonucleotide", ",".join(RNA_AUTHORS))
            or len(sequences[0][3]) != 11 or set(sequences[0][3]) != {RNA_MONOMER}
            or sequences[1] != ("2", "polypeptide(L)", ",".join(PROTEIN_AUTHORS), sequence[:190])):
        raise ValueError("Recheck the deposited RNA and P11940 residues 1–190")
    alignments = []
    for ref, authors, accession, end in (
        ("1", PROTEIN_AUTHORS, "P11940", "190"), ("2", RNA_AUTHORS, "1CVJ", "11")
    ):
        for author in authors:
            alignments.append((ref, "1CVJ", author, "1", end, accession, "1", end, "1", end))
    expect(cif, "struct_ref_seq", "ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg seq_align_end "
           "pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg pdbx_auth_seq_align_end",
           alignments)
    return sequences[0][-1], sequences[1][-1]


LAYOUT = Layout(
    RNA_LABELS, RNA_AUTHORS, PROTEIN_LABELS, PROTEIN_AUTHORS, protein_offset=0,
    nonpolymers={"3": ("AMP", tuple(AMP_LABELS)), "4": ("HOH", tuple(",".join(WATER_LABELS).split(",")))},
    extras=tuple(f"{amp},{water}" for amp, water in zip(AMP_LABELS, WATER_LABELS, strict=True)),
)


def coverage(cif: dict, rna: str, protein: str) -> dict:
    return partner_crystal.coverage(cif, rna, protein, LAYOUT)


def assemblies(cif: dict, chains: dict) -> list[dict]:
    return partner_crystal.assemblies(cif, chains, LAYOUT)


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    version = release(directory / HEADER, inputs[UNIPROT], HEADER_SHA256, RELEASE_AND_BODY)
    check_article(inputs[ARTICLE])
    sequence = reference(json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys))
    cif = read_cif(inputs[PDB])
    rna, segment = polymers(cif, sequence)
    copies = assemblies(cif, coverage(cif, rna, segment))
    if any(pair["protein"]["mixed_occupancy"] or pair["rna"]["with_unobserved_atoms"] for pair in copies):
        raise ValueError("Reassess mixed protein occupancy or missing RNA atoms")
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pdb": "1CVJ", "revision": "2.0",
                  "method": "X-RAY DIFFRACTION", "resolution_angstrom": 2.6},
        "observation": "Synthetic polyadenylate in complex with a PABPC1 fragment",
        "coordinates": "one-based inclusive", "assemblies": copies,
        "rna": {"entity": "1", "label_span": [1, 11], "synthetic": True, "taxon": None,
                "transcript": None, "sequence_sha256": hashlib.sha256(rna.encode()).hexdigest()},
        "assayed_protein": {"entity": "2", "label_span": [1, 190], "reference_span": [1, 190],
                            "assayed_isoform": None, "matched_residues": len(segment),
                            "segment_sha256": hashlib.sha256(segment.encode()).hexdigest()},
        "protein_reference": {
            "accession": "UniProtKB:P11940", "displayed": "P11940-1", "taxon": "NCBITaxon:9606",
            "release": version, "entry_version": 274,
            "sequence_version": 2, "length": len(sequence),
            "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        },
        "source_sha256": DIGESTS.copy(),
    }
    result = {"format_version": 2, "example": example}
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
    print(f"Verified one 1CVJ example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
