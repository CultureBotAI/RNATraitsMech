"""Verify the CFIm25 study in two crystals for #469, 2027-01-02 UTC.

Read private PubMed, PMC, UniProtKB and versioned wwPDB inputs. Check both
deposits against one reference. Save one sequence-free assessment on request.
"""

import argparse
import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from bs4 import BeautifulSoup

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.partner_crystal import Layout, coverage, expect
from scripts.adhoc.partner_sources import check_study, primary_abstract, release, snapshots
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.screen_partner_candidates import cfim_polymers, screen_polymers
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp/partner469"
PMID, DOI, PMCID = "20479262", "10.1073/pnas.1000848107", "PMC2890493"
TITLE = ("Structural basis of UGUA recognition by the Nudix protein CFI(m)25 and implications "
         "for a regulatory role in mRNA 3' processing.")
UNIPROT, HEADER = "O43809.json", "O43809.json.headers"
ARTICLE, PAPER = "PMID_20479262.xml", "PMC2890493.html"
FILES = {"3MDI": "3mdi-v1-2.cif.gz", "3MDG": "3mdg-v1-2.cif.gz"}
DIGESTS = {
    FILES["3MDI"]: "1440d15a516daba08ddb56a13a1ba21bbebd35f86ad5938af6712bf527f2cf00",
    FILES["3MDG"]: "7215e7bbb6a6576c73d213ebd6b41b891d8795d9a2151955be423badb27d6641",
    UNIPROT: "d31928dd3216f875cbe5b2fe50e18311ba41f1ac98b4e3f095785dc87eda6477",
    ARTICLE: "022e202cef88af7bae67f7bbc0d6c9fe98c2dcaaecac29b1949bae6568f1bc7c",
    PAPER: "67b9178795cf584847e254875308ffa5dfdd37f84305c76ca86510a63a431b88",
}
HEADER_SHA256 = "d25f8907f445329e05fc1b7fdf3f9cc0a031d754e363b6fbccbca768209583eb"
RELEASE_AND_BODY = "d7e0fa3b496737727827729fde8b57d0a66e6a2f7f40146f6354aaedf8a64193"
PROTEIN_SHA256 = "59fbd9c8e5b72d29861ef54feacd32a28e0c8fe61f190e1a8211caefdfba725b"
RNA_SHA256 = {
    "3MDG": "94b0cc2d333a1a02ec732161f2b8f8b082f73921d6a68501910f33aee28d6fca",
    "3MDI": "e79686e05fbf5c55791d0697bbad486b8cd3f78d31d7d44be076a4927dab679e",
}
TEXT_SHA256 = (
    "6d0a7771f9e101b1503595ce7487a244abfb1675403dd9f404bb87c5d17a511e",
    "20ada4f31ca751f27bafbe2a2135b4538784daf91bdcec40c2f745c27fc9366e",
)
RESOLUTION = {"3MDG": "2.22", "3MDI": "2.070"}
FIRST = {"3MDG": (28, 18), "3MDI": (29, 21)}
DOMAIN = {"evidenceCode": "ECO:0000255", "source": "PROSITE-ProRule", "id": "PRU00794"}


def digest(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def reject_duplicate(attrs, key, value):
    raise ValueError("Duplicate HTML attribute")


def evidence(article: bytes, paper: bytes, rnas: dict[str, str]) -> None:
    """Bind the curated interpretation to the exact Results paragraph and caption."""
    abstract = primary_abstract(article, PMID, DOI, TITLE)
    ids = ET.fromstring(article).findall("PubmedArticle/PubmedData/ArticleIdList/ArticleId")
    if ([i.text for i in ids if i.get("IdType") == "pmc"] != [PMCID]
            or "CFI(m)25 homodimer" not in abstract
            or f"{rnas['3MDI']} and {rnas['3MDG']} RNA" not in abstract):
        raise ValueError("Recheck PubMed study, homodimer and both RNA identities")
    html = BeautifulSoup(paper.decode(), "html.parser", on_duplicate_attribute=reject_duplicate)
    for field, value in (("citation_doi", DOI), ("citation_pmid", PMID)):
        if [m.get("content") for m in html.find_all("meta", attrs={"name": field})] != [value]:
            raise ValueError("Recheck manuscript identity")
    url = f"https://pmc.ncbi.nlm.nih.gov/articles/{PMCID}/"
    if [link.get("href") for link in html.select('link[rel="canonical"]')] != [url]:
        raise ValueError("Recheck the PMC article link")
    for key in ("SEC1", "sec2", "F1"):
        if len(html.find_all(id=key)) != 1:
            raise ValueError("Ambiguous PMC locator")
    (section,) = html.select("section#SEC1 > section#sec2")
    (caption,) = section.select("figure#F1 > figcaption")
    (paragraph,) = [p for p in section.find_all("p", recursive=False)
                    if "asymmetric unit" in p.get_text() and "A6" in p.get_text()]
    hashes = tuple(digest(" ".join(node.get_text().split())) for node in (paragraph, caption))
    if hashes != TEXT_SHA256:
        raise ValueError(f"Recheck Results and Figure 1 evidence {hashes}")


def reference(entry: dict, rnas: dict[str, str]) -> str:
    audit, seq = entry["entryAudit"], entry["sequence"]
    name = entry["proteinDescription"]["recommendedName"]["fullName"]["value"]
    if (entry["primaryAccession"] != "O43809" or entry["uniProtkbId"] != "CPSF5_HUMAN"
            or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 9606 or entry["genes"][0]["geneName"]["value"] != "NUDT21"
            or name != "Cleavage and polyadenylation specificity factor subunit 5"
            or encoded([audit["entryVersion"], audit["sequenceVersion"], seq["length"]])
            != encoded([213, 1, 227])
            or len(seq["value"]) != 227 or digest(seq["value"]) != PROTEIN_SHA256
            or any(c["commentType"] == "ALTERNATIVE PRODUCTS" for c in entry["comments"])):
        raise ValueError("Recheck the reviewed CFIm25 reference")
    features = []
    for f in entry["features"]:
        if f["type"] not in {"Chain", "Domain", "Sequence conflict"}:
            continue
        start, end = (f["location"][key] for key in ("start", "end"))
        if any(p["modifier"] != "EXACT" or type(p["value"]) is not int for p in (start, end)):
            raise ValueError("Recheck reference feature endpoints")
        features.append((f["type"], f["description"], f.get("featureId"), start["value"], end["value"]))
        if f["type"] == "Domain" and f.get("evidences") != [DOMAIN]:
            raise ValueError("Recheck Nudix annotation evidence")
    if sorted(features) != [
        ("Chain", name, "PRO_0000057150", 2, 227), ("Domain", "Nudix hydrolase", None, 76, 201),
        ("Sequence conflict", "in Ref. 2; CAG33200", None, 57, 57),
        ("Sequence conflict", "in Ref. 3; CAD97606", None, 112, 112),
        ("Sequence conflict", "in Ref. 3; CAD97606", None, 218, 218),
    ]:
        raise ValueError("Recheck the mature chain, domain and other reference conflicts")
    for pdb, resolution in RESOLUTION.items():
        links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", pdb)]
        props = [("Chains", "A/B=1-227"), ("Method", "X-ray"), ("Resolution", resolution[:4] + " A")]
        if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != props:
            raise ValueError("Recheck UniProtKB links to both deposits")
    check_study(entry, PMID, DOI, TITLE,
                f"X-RAY CRYSTALLOGRAPHY IN COMPLEXES WITH RNA {rnas['3MDI']} AND {rnas['3MDG']}",
                "FUNCTION", "SUBUNIT", "MUTAGENESIS OF GLU-55; ARG-63; GLU-81 AND PHE-103")
    return seq["value"]


def polymers(cif: dict, pdb: str, protein: str, rna: str) -> int:
    starts, aligned = screen_polymers(cif, pdb, PMID, cfim_polymers(pdb))
    first = 1 if pdb == "3MDI" else 2
    if (digest(rna) != RNA_SHA256[pdb] or set(rna) - set("ACGU")
            or starts != {"AAUAAA": [], "AUUAAA": [], "UGUA": [first]}
            or aligned != {("O43809", "?", 1, 227): protein}):
        raise ValueError("Recheck deposited sequence, motif placement and protein match")
    expect(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
           [("primary", PMID, DOI, TITLE)])
    expect(cif, "pdbx_audit_revision_history",
           "data_content_type major_revision minor_revision revision_date",
           [("Structure model", "1", str(i), date)
            for i, date in enumerate(("2010-06-02", "2011-07-13", "2023-09-06"))])
    expect(cif, "exptl", "method", [("X-RAY DIFFRACTION",)])
    expect(cif, "refine", "ls_d_res_high", [(RESOLUTION[pdb],)])
    expect(cif, "entity", "id type src_method pdbx_number_of_molecules", [
        ("1", "polymer", "man", "2"), ("2", "polymer", "syn", "1"),
        ("3", "non-polymer", "syn", "2" if pdb == "3MDI" else "3"),
        ("4", "water", "nat", "277" if pdb == "3MDI" else "206"),
    ])
    expect(cif, "entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id pdbx_host_org_ncbi_taxonomy_id",
           [("1", "9606", "562")])
    expect(cif, "entity_poly", "entity_id pdbx_target_identifier nstd_monomer nstd_linkage",
           [("1", "?", "no", "no"), ("2", "?", "no", "no")])
    refs = rows(cif, "struct_ref", "id db_code pdbx_align_begin pdbx_seq_one_letter_code")
    if sorted((key, code, start, "".join(seq.split())) for key, code, start, seq in refs) != [
        ("1", "CPSF5_HUMAN", "1", protein), ("2", pdb, "?", rna),
    ]:
        raise ValueError("Recheck both reference sequences")
    expect(cif, "struct_ref_seq", "align_id ref_id pdbx_strand_id pdbx_auth_seq_align_beg "
           "pdbx_auth_seq_align_end pdbx_seq_align_beg_ins_code pdbx_seq_align_end_ins_code "
           "pdbx_db_align_beg_ins_code pdbx_db_align_end_ins_code",
           [(str(i), "1" if i < 3 else "2", chain, "1", "227" if i < 3 else "6", "?", "?", "?", "?")
            for i, chain in enumerate("ABC", 1)])
    if any(k.startswith(("_struct_ref_seq_dif.", "_pdbx_entity_src_syn.")) for k in cif):
        raise ValueError("Reassess deposited differences or RNA source")
    return first


# Explicit reviewed site lists. The only zero alternate is A at 3MDI A218 CD1.
ALTERNATES = {
    "3MDI": {
        ("A", 126): "CA CB OG1 CG2", ("A", 128): "CA CB CG1 CG2 CD1",
        ("B", 128): "CA CB CG1 CG2 CD1", ("A", 137): "N CA C O CB CG CD OE1 NE2",
        ("A", 218): "CA CB CG CD1 CD2", ("B", 79): "CA CB OG1 CG2",
    },
    "3MDG": {
        ("A", 58): "CA CB OG", ("A", 154): "CA CB CG CD OE1 OE2",
        ("B", 24): "CA CB CG CD1 CD2 CE1 CE2 CZ OH", ("B", 68): "CA CB CG CD NE CZ NH1 NH2",
        ("B", 78): "CA CB CG CD NE CZ NH1 NH2", ("B", 79): "CA CB OG1 CG2",
    },
}
ZERO = {
    "3MDI": {
        ("A", 29): "CG CD CE NZ", ("A", 218): "CD1",
        ("B", 89): "CB CG ND1 CD2 CE1 NE2", ("B", 192): "CD CE NZ",
    },
    "3MDG": {
        ("A", 73): "CG CD CE NZ", ("A", 189): "CG CD CE NZ",
        ("B", 105): "CE NZ", ("B", 192): "CE NZ",
        ("C", 1): "O5' C5' N1 C2 O2 N3 C4 O4 C5 C6",
    },
}


def crystal(cif: dict, pdb: str, protein: str, rna: str) -> dict:
    is_i = pdb == "3MDI"
    glycerol, water = ("DE", "FGH") if is_i else ("DEF", "GHI")
    layout = Layout("C", "C", "AB", "AB", 0, {"3": ("GOL", tuple(glycerol)), "4": ("HOH", tuple(water))},
                    (), rna_entity="2", protein_entity="1")
    sites = {}
    for (label, pos), names in ALTERNATES[pdb].items():
        for atom in names.split():
            if (label, pos, atom) == ("A", 218, "CD1"):
                pair = ("0.00", "0.50")
            elif (label, pos) == ("B", 78):
                pair = ("0.70", "0.30")
            else:
                pair = ("0.50", "0.50")
            sites[label, pos, atom] = {"A": pair[0], "B": pair[1]}
    exception = ("A", 218, "CD1", "A") if is_i else None
    chains = coverage(cif, rna, protein, layout, alternate_sites=sites, zero_alternate=exception)
    expect(cif, "pdbx_unobs_or_zero_occ_atoms",
           "label_asym_id label_seq_id label_atom_id label_alt_id occupancy_flag", [
               (label, str(pos), atom, "A" if (label, pos, atom) == ("A", 218, "CD1") else "?", "0")
               for (label, pos), names in ZERO[pdb].items() for atom in names.split()
           ])
    for label, first in zip("ABC", (*FIRST[pdb], 1), strict=True):
        expected = [[first, 6 if label == "C" else 227]]
        if any(chains[label][field] != expected for field in ("with_coordinates", "any_positive_occupancy")):
            raise ValueError("Recheck individual chain coverage")
    if not is_i:
        fields = "label_asym_id label_seq_id label_atom_id occupancy"
        positive = {name for label, pos, name, value in rows(cif, "atom_site", fields)
                    if label == "C" and pos == "1" and float(value) > 0}
        if positive != {"C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'"}:
            raise ValueError("Recheck partially modeled first RNA position")
    details = "author_and_software_defined_assembly" if is_i else "author_defined_assembly"
    expect(cif, "pdbx_struct_assembly", "id details oligomeric_details oligomeric_count",
           [("1", details, "trimeric", "3")])
    expect(cif, "pdbx_struct_oper_list", "id type symmetry_operation", [("1", "identity operation", "x,y,z")])
    expect(cif, "pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list",
           [("1", "1", ",".join("ABC" + glycerol + water))])
    return {"id": "1", "operation": "identity", "chains": chains}


def deposit(cif: dict, pdb: str, protein: str, rna: str) -> dict:
    first = polymers(cif, pdb, protein, rna)
    assembly = crystal(cif, pdb, protein, rna)
    # Results and Figure 1 use 0–5 for 3MDG. All positions below are archive labels.
    is_i = pdb == "3MDI"
    return {
        "revision": "1.2", "resolution_angstrom": RESOLUTION[pdb], "assembly": assembly,
        "rna": {
            "entity": "2", "chain": "C", "synthetic": True, "taxon": None, "transcript": None,
            "label_span": [1, 6], "author_span": [1, 6], "sequence_sha256": digest(rna),
            "motif": "UGUA", "motif_span": [first, first + 3], "exact_aauaaa_match": False,
        },
        "alignments": [
            {"chain": label, "entity": "1", "label_span": [1, 227], "author_span": [1, 227],
             "reference_span": [1, 227], "matched_residues": len(protein), "segment_sha256": digest(protein)}
            for label in "AB"
        ],
        "reported_crystal_contacts": {
            "source": PMCID, "section": "sec2", "figure": "1C" if is_i else "1B",
            "paper_number_minus_label": 0 if is_i else -1,
            "local_A_pocket": [1, 2, 3] if is_i else [2, 3, 4, 5],
            "adjacent_dimer_B_s_pocket": [4, 5] if is_i else [6],
            "G_A_interaction": [2, 6] if is_i else [3, 5],
            "first_base_density_convincing": is_i,
            "figure_1A_terminal_base_conflict": not is_i,
        },
    }


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    version = release(directory / HEADER, inputs[UNIPROT], HEADER_SHA256, RELEASE_AND_BODY)
    if version != "2026_04":
        raise ValueError("Recheck the UniProtKB release")
    cifs = {pdb: read_cif(inputs[name]) for pdb, name in FILES.items()}
    rnas = {}
    for pdb, cif in cifs.items():
        polymers_in_file = rows(cif, "entity_poly", "entity_id pdbx_seq_one_letter_code")
        (rna,) = ["".join(raw.split()) for key, raw in polymers_in_file if key == "2"]
        rnas[pdb] = rna
    evidence(inputs[ARTICLE], inputs[PAPER], rnas)
    protein = reference(json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys), rnas)
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pmcid": PMCID, "method": "X-RAY DIFFRACTION"},
        "observation": "UGUA recognition by the human CFIm25 homodimer",
        "coordinates": "one-based inclusive", "assayed_isoform": None,
        "source_taxon": "NCBITaxon:9606", "expression_host": "NCBITaxon:562",
        "protein_reference": {
            "accession": "UniProtKB:O43809", "displayed": None, "taxon": "NCBITaxon:9606",
            "release": version, "entry_version": 213, "sequence_version": 1, "length": len(protein),
            "sequence_sha256": digest(protein), "chain_id": "PRO_0000057150", "mature_span": [2, 227],
            "domain": {"description": "Nudix hydrolase", "reference_span": [76, 201], "evidence": DOMAIN},
            "other_reference_conflicts": {"CAG33200": [57], "CAD97606": [112, 218]},
        },
        "deposits": {pdb: deposit(cif, pdb, protein, rnas[pdb]) for pdb, cif in cifs.items()},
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
    print(f"Verified one CFIm25 study, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
