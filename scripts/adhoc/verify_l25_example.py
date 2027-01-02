"""Verify L25 with both 5S RNA strands in 1DFU for #429, 2027-01-02 UTC.

Read private PubMed, UniProtKB, wwPDB and selected PMC Results evidence.
Keep the two deposited polymers separate from the authors' duplex description.
Save one sequence-free observation only on request.
"""

import argparse
import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.partner_crystal import Layout, SecondStrand, coverage, expect
from scripts.adhoc.partner_sources import check_study, primary_abstract, release, snapshots
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp/partner429"
UNIPROT, PDB = "P68919.json", "1dfu-v1-3.cif.gz"
ARTICLE, RESULTS = "PMID_10696113.xml", "PMC15747.results.json"
DIGESTS = {
    UNIPROT: "fb5eea72d2d5b2c55283a7776d59a54824870494134b235b7f19883e76eed068",
    PDB: "a261d45df3281c2526ea1223717416ff1e6ea80767dd78116681ad5ce7f5effb",
    ARTICLE: "24fa2f6007649d634ccd900810d5bad2d6435d2b8402e844430c70b2cb54938f",
    RESULTS: "944847f0c5b17db6963a971181b1b1894aa84a233b8f8d54e6e7e41349e387d5",
}
HEADER = "P68919.json.headers"
HEADER_SHA256 = "d2bbe90492db5b508107df2b503268ac49b154e39bf394eeb2e23de0c57e2f32"
RELEASE_AND_BODY = "cd6f503891cc76b01c79d952b0e2ac8a3df84bd9c970bab05a8a64d217c27e28"
RNA_SHA256 = {
    "1": "24ab9ee9748c33ecf76ce47157104cc37c855efbadba4a19ccc4969f3cdfde49",
    "2": "e7fd6c81fe72c17df4ed8869a45bd8ca676646584572d84a1323462f039d6003",
}
PROTEIN_SHA256 = "28b0c1fb7c8669ccfac0beb75e76d4d36176b11143e58521c9a2234e76394930"
ALTERNATIVE_SHA256 = "96cda426261aa4a09b1f77931267967fb5a6eec7d5ec4f1a4866738bfdf6a320"
EXCERPT_SHA256 = (
    "3dfc2b5300f549419deb9ec06250dcfe9f34510fc8caa94e16e2ee433ca89106",
    "85c2491d969669a72d3998d576543711d771f532a6f20e51b6e5f03d6d13f56f",
)
PMID, DOI, PMCID = "10696113", "10.1073/pnas.97.5.2023", "PMC15747"
TITLE = ("Structure of Escherichia coli ribosomal protein L25 complexed with a "
         "5S rRNA fragment at 1.8-A resolution.")
SECTION = "Overall Structure of the L25-RNA Complex."
LAYOUT = Layout(
    "A", "M", "C", "P", protein_offset=0, rna_offset=90, protein_entity="3",
    nonpolymers={"4": ("MG", tuple("DEFGH")), "5": ("HOH", tuple("IJK"))},
    extras=("D,E,F,G,H,I,J,K",),
)


def digest(value: str) -> str:
    return hashlib.sha256(value.encode("utf-8")).hexdigest()


def check_article(data: bytes, extract: bytes) -> None:
    abstract = primary_abstract(data, PMID, DOI, TITLE)
    ids = ET.fromstring(data).findall("PubmedArticle/PubmedData/ArticleIdList/ArticleId")
    if [i.text for i in ids if i.get("IdType") == "pmc"] != [PMCID]:
        raise ValueError("Recheck the PubMed link to the Results")
    terms = ("ribosomal protein L25 bound to an 18-base pair portion of 5S ribosomal RNA",
             "loop E", "1.8-A resolution")
    if not all(term in abstract for term in terms):
        raise ValueError("Recheck the L25–RNA experiment")
    # The abstract identifies the duplex. Only the two reviewed Results excerpts
    # establish the 3′ overhangs and their unpaired state in this crystal.
    selection = json.loads(extract, object_pairs_hook=unique_keys)
    excerpts = selection.pop("excerpts")
    expected = {
        "pmcid": PMCID, "pmid": PMID, "doi": DOI, "section": SECTION,
        "url": f"https://pmc.ncbi.nlm.nih.gov/articles/{PMCID}/",
        "representation": "Two selected excerpts from consecutive paragraphs of the rendered PMC article",
    }
    if (selection != expected or not isinstance(excerpts, list)
            or not all(isinstance(x, str) for x in excerpts)
            or tuple(map(digest, excerpts)) != EXCERPT_SHA256):
        raise ValueError("Recheck the selected Results evidence for the overhangs")


def check_features(entry: dict, sequence: str) -> None:
    """The conflict belongs to a different reference, not the deposited L25 protein."""
    observed = []
    for feature in entry["features"]:
        kind = feature["type"]
        if kind not in {"Sequence conflict", "Chain", "Domain"}:
            continue
        span = []
        for side in ("start", "end"):
            point = feature["location"][side]
            if type(point["value"]) is not int or point["modifier"] != "EXACT":
                raise ValueError("Recheck L25 feature endpoints")
            span.append(point["value"])
        observed.append((kind, feature.get("featureId"), span))
        if kind == "Sequence conflict":
            alt = feature["alternativeSequence"]
            if (feature["description"] != "in Ref. 6; AAA16413"
                    or feature["evidences"] != [{"evidenceCode": "ECO:0000305"}]
                    or alt["originalSequence"] != sequence[85:94]
                    or list(map(digest, alt["alternativeSequences"])) != [ALTERNATIVE_SHA256]):
                raise ValueError("Recheck the separate L25 sequence conflict")
    expected = [("Chain", "PRO_0000181478", [1, 94]), ("Sequence conflict", None, [86, 94])]
    if sorted(observed, key=lambda row: row[0]) != expected:
        raise ValueError("Recheck L25 chain, domains and conflict interval")


def reference(entry: dict) -> str:
    audit, sequence = entry["entryAudit"], entry["sequence"]
    name = entry["proteinDescription"]["recommendedName"]["fullName"]["value"]
    if (entry["primaryAccession"] != "P68919" or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 83333 or entry["genes"][0]["geneName"]["value"] != "rplY"
            or name != "Large ribosomal subunit protein bL25"
            or audit["entryVersion"] != 182 or type(audit["sequenceVersion"]) is not int
            or audit["sequenceVersion"] != 1 or len(sequence["value"]) != 94 or sequence["length"] != 94
            or digest(sequence["value"]) != PROTEIN_SHA256
            or any(c["commentType"] == "ALTERNATIVE PRODUCTS" for c in entry["comments"])):
        raise ValueError("Recheck the L25 reference")
    check_features(entry, sequence["value"])
    links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", "1DFU")]
    expected = [("Chains", "P=1-94"), ("Method", "X-ray"), ("Resolution", "1.80 A")]
    if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != expected:
        raise ValueError("Recheck UniProtKB structure link")
    check_study(entry, PMID, DOI, TITLE, "X-RAY CRYSTALLOGRAPHY BOUND TO A FRAGMENT OF 5S RRNA")
    return sequence["value"]


def align(cif: dict) -> None:
    expect(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform pdbx_align_begin "
           "pdbx_seq_one_letter_code", [
               ("1", "UNP", "P68919", "3", "?", "?", "?"),
               ("2", "PDB", "1DFU", "1", "?", "?", "?"),
               ("3", "PDB", "1DFU", "2", "?", "?", "?"),
           ])
    expect(cif, "struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
           "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
           "pdbx_auth_seq_align_end", [
               ("1", "1", "1DFU", "P", "1", "94", "P68919", "1", "94", "1", "94"),
               ("2", "2", "1DFU", "M", "1", "19", "1DFU", "91", "109", "91", "109"),
               ("3", "3", "1DFU", "N", "1", "19", "1DFU", "68", "86", "68", "86"),
           ])
    expect(cif, "struct_ref_seq", "pdbx_seq_align_beg_ins_code pdbx_seq_align_end_ins_code "
           "pdbx_db_align_beg_ins_code pdbx_db_align_end_ins_code", [("?", "?", "?", "?")] * 3)
    if any(k.startswith("_struct_ref_seq_dif.") for k in cif):
        raise ValueError("Reassess deposited sequence differences")


def polymers(cif: dict, sequence: str) -> tuple[str, str]:
    history = rows(cif, "pdbx_audit_revision_history",
                   "data_content_type major_revision minor_revision revision_date")
    models = [(int(a), int(b), date) for kind, a, b, date in history if kind == "Structure model"]
    if (cif["_entry.id"] != ["1DFU"] or not models or max(models) != (1, 3, "2024-02-07")
            or cif["_exptl.method"] != ["X-RAY DIFFRACTION"] or cif["_refine.ls_d_res_high"] != ["1.8"]):
        raise ValueError("Expected 1DFU revision 1.3")
    expect(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
           [("primary", PMID, DOI, TITLE)])
    expect(cif, "entity", "id type src_method", [
        ("1", "polymer", "syn"), ("2", "polymer", "syn"), ("3", "polymer", "man"),
        ("4", "non-polymer", "syn"), ("5", "water", "nat"),
    ])
    expect(cif, "entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id pdbx_host_org_ncbi_taxonomy_id",
           [("3", "562", "562")])
    expect(cif, "pdbx_entity_src_syn", "entity_id ncbi_taxonomy_id", [("1", "?"), ("2", "?")])
    expect(cif, "entity_poly", "entity_id type pdbx_strand_id pdbx_target_identifier nstd_monomer", [
        ("1", "polyribonucleotide", "M", "?", "no"), ("2", "polyribonucleotide", "N", "?", "no"),
        ("3", "polypeptide(L)", "P", "?", "no"),
    ])
    align(cif)
    sequences = {}
    for key, raw, canonical in rows(cif, "entity_poly", "entity_id pdbx_seq_one_letter_code "
                                    "pdbx_seq_one_letter_code_can"):
        sequences[key] = "".join(raw.split())
        if sequences[key] != "".join(canonical.split()):
            raise ValueError("Reassess modified monomers")
    if sequences["3"] != sequence:
        raise ValueError("Recheck the full deposited protein against P68919")
    for key in ("1", "2"):
        strand = sequences[key]
        if len(strand) != 19 or set(strand) - set("ACGU") or digest(strand) != RNA_SHA256[key]:
            raise ValueError("Recheck RNA identity and both complete 19-residue strands")
    return sequences["1"], sequences["2"]


def crystal(cif: dict, first: str, second: str, protein: str) -> list[dict]:
    chains = coverage(cif, first, protein, LAYOUT, second_rna=SecondStrand("2", "B", "N", 67, second),
                      atom_table_absent=True, residue_table_absent=True)
    expect(cif, "pdbx_struct_oper_list", "id type", [("1", "identity operation")])
    expect(cif, "pdbx_struct_assembly", "id details oligomeric_details oligomeric_count",
           [("1", "author_defined_assembly", "trimeric", "3")])
    groups = list(rows(cif, "pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list"))
    if (len(groups) != 1 or groups[0][:2] != ("1", "1")
            or sorted(groups[0][2].split(",")) != list("ABCDEFGHIJK")):
        raise ValueError("Recheck both RNA strands, protein and nonpolymers in the assembly")
    return [{"assembly": "1", "rna_strands": [chains["A"], chains["B"]], "protein": chains["C"]}]


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    version = release(directory / HEADER, inputs[UNIPROT], HEADER_SHA256, RELEASE_AND_BODY)
    check_article(inputs[ARTICLE], inputs[RESULTS])
    sequence = reference(json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys))
    cif = read_cif(inputs[PDB])
    first, second = polymers(cif, sequence)
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pdb": "1DFU", "revision": "1.3",
                  "method": "X-RAY DIFFRACTION", "resolution_angstrom": 1.8},
        "observation": "L25 bound to a two-strand 5S RNA fragment containing loop E",
        "coordinates": "one-based inclusive", "assemblies": crystal(cif, first, second, sequence),
        "rna": {
            "taxon": None, "transcript": None, "synthetic": True,
            "strands": [
                {"entity": "1", "label_chain": "A", "author_chain": "M", "label_span": [1, 19],
                 "author_span": [91, 109], "sequence_sha256": digest(first)},
                {"entity": "2", "label_chain": "B", "author_chain": "N", "label_span": [1, 19],
                 "author_span": [68, 86], "sequence_sha256": digest(second)},
            ],
            "reported_duplex": {"motif": "loop E", "base_pairs": 18, "unpaired_3prime_per_strand": 1,
                                "scope": "crystal", "abstract": f"PMID:{PMID}", "results": PMCID},
        },
        "assayed_protein": {
            "entity": "3", "label_span": [1, 94], "reference_span": [1, 94], "author_span": [1, 94],
            "assayed_isoform": None, "matched_residues": len(sequence), "segment_sha256": digest(sequence),
            "source_taxon": "NCBITaxon:562", "expression_host": "NCBITaxon:562",
        },
        "protein_reference": {
            "accession": "UniProtKB:P68919", "displayed": None, "taxon": "NCBITaxon:83333",
            "release": version, "entry_version": 182, "sequence_version": 1, "length": len(sequence),
            "sequence_sha256": digest(sequence), "chain_id": "PRO_0000181478",
            "reported_conflict": {"reference_span": [86, 94], "other_sequence": "AAA16413",
                                  "evidence": "ECO:0000305"},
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
    print(f"Verified one 1DFU example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
