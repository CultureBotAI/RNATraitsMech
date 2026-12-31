"""Verify the second PUM1 experiment for #373, 2026-12-31 UTC.

Read pinned private PubMed, BioC, wwPDB and UniProtKB inputs. Return a
single observation with explicit search-model provenance and, on request,
save it once. The earlier experiment is checked in the series replay.
"""

import argparse
import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_pum1_example as pum1
from scripts.adhoc.partner_crystal import Layout, assemblies, coverage, expect
from scripts.adhoc.partner_sources import primary_abstract, release, snapshots
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp/partner373"
UNIPROT, HEADER = pum1.UNIPROT, pum1.HEADER
HEADER_SHA256, RELEASE_AND_BODY = pum1.HEADER_SHA256, pum1.RELEASE_AND_BODY
PDB, ARTICLE, MANUSCRIPT = "3q0n-v1-3.cif.gz", "PMID_21397187.xml", "PMC3063405.bioc.xml"
DIGESTS = {
    UNIPROT: pum1.DIGESTS[UNIPROT],
    PDB: "51211e97ed80948d9812921f4e7576d728f99c3547249681da284591befac699",
    ARTICLE: "ca7d6e206a3d221794848a142e7ede487538bfc97b9261a6e4f9d810f173e627",
    MANUSCRIPT: "f629c38cb0804be7c802e256736e1d4af9e57c00a56040a0aa99e24135b49ca0",
}
RNA_SHA256 = "a5048c4f0f4dcdac245cb104bfd93f5913888d764407e9960f1f48467c6c27f7"
# Reviewed BioC Methods assignment up to the first period, with normalized whitespace.
MODEL_SENTENCE_SHA256 = "3e6cf10204d1f217589d5118f308f2177fa1bc1395c6a378b90f38463e4ed246"
PMID, DOI = "21397187", "10.1016/j.str.2010.12.019"
TITLE = "Alternate modes of cognate RNA recognition by human PUMILIO proteins."
POSITIONS = ("X-RAY CRYSTALLOGRAPHY IN COMPLEX WITH CONSENSUS MRNA", "FUNCTION", "RNA-BINDING", "DOMAIN")
DEPOSITS = ["3Q0L", "3Q0M", "3Q0N", "3Q0O", "3Q0P", "3Q0Q", "3Q0R", "3Q0S"]
LAYOUT = Layout(
    "CD", "CD", "AB", "AB", protein_offset=827, rna_entity="2", protein_entity="1",
    nonpolymers={"3": ("HOH", tuple("EFGH"))}, extras=("E,G", "F,H"),
    assembly_details="author_and_software_defined_assembly",
)
ALTERNATES = {("A", 105, atom): {"A": "0.44", "B": "0.56"} for atom in ("CA", "CB", "CG", "SD", "CE")}


def check_article(data: bytes) -> None:
    abstract = primary_abstract(data, PMID, DOI, TITLE)
    root = ET.fromstring(data)
    pmc = root.findall("./PubmedArticle/PubmedData/ArticleIdList/ArticleId[@IdType='pmc']")
    banks = root.findall("./PubmedArticle/MedlineCitation/Article/DataBankList/DataBank[DataBankName='PDB']")
    if (not all(word in abstract for word in ("PUM1", "PUM2", "crystal structures", "erk2"))
            or [x.text for x in pmc] != ["PMC3063405"] or len(banks) != 1
            or [x.text for x in banks[0].findall("AccessionNumberList/AccessionNumber")] != DEPOSITS):
        raise ValueError("Recheck the article, manuscript and sibling deposits")


def check_table(xml: str) -> None:
    """Read the paired protein and RNA headings, including the spanned columns."""
    table = ET.fromstring(xml)
    header = table.findall("thead/tr")
    body = table.findall("tbody/tr")
    if len(header) != 2 or len(body) < 2:
        raise ValueError("Recheck Table 1 layout")
    # Filtering the children by tag would silently shift a mixed header or body row.
    if (any(cell.tag != "th" for row in header for cell in row)
            or any(cell.tag != "td" for row in body[:2] for cell in row)):
        raise ValueError("Unexpected Table 1 cell type")
    proteins = [(cell.text or "", cell.get("colspan", "1")) for cell in header[0]]
    rnas, ids, resolutions = list(header[1]), list(body[0]), list(body[1])
    column = DEPOSITS.index("3Q0N") + 1
    if (proteins != [("", "1"), ("PUM1-HD", "5"), ("PUM2-HD", "3")]
            or [x.text for x in ids] != ["PDB ID", *DEPOSITS]
            or len(rnas) != len(ids) or len(resolutions) != len(ids)
            or any(cell.get("colspan", "1") != "1" for cell in rnas + ids + resolutions)
            or any(cell.get("rowspan", "1") != "1" for cell in table.iter() if cell.tag in ("th", "td"))
            or rnas[0].text != "RNA" or "".join(rnas[column].itertext()).replace(" ", "") != "erk2NRE"
            or resolutions[0].text != "Resolution, Å" or resolutions[column].text != "50-2.4"):
        raise ValueError("Recheck the PUM1, erk2 and 3Q0N column in Table 1")


def check_manuscript(data: bytes) -> None:
    """The archive's starting-model field is unknown. The paper supplies its ID."""
    docs = ET.fromstring(data).findall("document")
    if len(docs) != 1 or docs[0].findtext("id") != "3063405":
        raise ValueError("Wrong BioC manuscript")
    passages = docs[0].findall("passage")
    title = passages[0].findtext("text", "") if passages else ""
    if title.casefold().rstrip(".") != TITLE.casefold().rstrip("."):
        raise ValueError("Recheck manuscript title")
    for key, expected in (("doi", DOI), ("pmid", PMID), ("pmc", "3063405")):
        if [n.text for n in passages[0].findall(f"infon[@key='article-id_{key}']")] != [expected]:
            raise ValueError("Recheck manuscript identifiers")
    methods = [" ".join(p.findtext("text", "").split()) for p in passages
               if p.findtext("infon[@key='section_type']") == "METHODS"]
    # The caption and footnote share the table identifier in this BioC record.
    tables = [p for p in passages if p.findtext("infon[@key='id']") == "T1"
              and p.findtext("infon[@key='section_type']") == "TABLE"
              and p.findtext("infon[@key='type']") == "table"]
    payloads = [n.text for table in tables for n in table.findall("infon[@key='xml']")]
    # This manuscript reports both proteins. Bind the model to the same
    # affirmative statement as the two complex types in the reviewed methods.
    prefix = ("The structures of PUM1-HD:RNA and PUM2-HD:RNA complexes "
              "were determined by molecular replacement ")
    assignments = [m.partition(".")[0] for m in methods if m.startswith(prefix)]
    if (not any("Diffraction data were collected" in m for m in methods)
            or len(assignments) != 1 or "PDB ID: 1M8Y) as a search model" not in assignments[0]
            or hashlib.sha256(assignments[0].encode()).hexdigest() != MODEL_SENTENCE_SHA256
            or len(tables) != 1 or len(payloads) != 1 or not payloads[0]):
        raise ValueError("Recheck diffraction data, model reuse and Table 1")
    check_table(payloads[0])


def reference(entry: dict) -> str:
    return pum1.checked_reference(entry, "3Q0N", "2.40 A", PMID, DOI, TITLE, POSITIONS)


def polymers(cif: dict, sequence: str) -> tuple[str, str]:
    """Verify this data collection and the complete deposited polymers."""
    fields = {
        "_entry.id": "3Q0N", "_exptl.method": "X-RAY DIFFRACTION",
        "_diffrn_detector.pdbx_collection_date": "2008-07-05",
        "_symmetry.space_group_name_H-M": "C 1 2 1",
        "_refine.ls_d_res_high": "2.4", "_reflns.number_obs": "31306",
        "_refine.ls_number_reflns_obs": "31306",
        "_refine.pdbx_starting_model": "?",
        "_refine.pdbx_method_to_determine_struct": "MOLECULAR REPLACEMENT",
    }
    history = rows(cif, "pdbx_audit_revision_history",
                   "data_content_type major_revision minor_revision revision_date")
    models = [(int(a), int(b), date) for kind, a, b, date in history if kind == "Structure model"]
    if (not models or max(models) != (1, 3, "2024-02-21")
            or any(cif.get(key) != [value] for key, value in fields.items())):
        raise ValueError("Reassess 3Q0N revision 1.3 and its diffraction data")
    expect(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
           [("primary", PMID, DOI, TITLE)])
    expect(cif, "entity", "id type src_method", [
        ("1", "polymer", "man"), ("2", "polymer", "syn"), ("3", "water", "nat"),
    ])
    expect(cif, "entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", [("1", "9606")])
    expect(cif, "pdbx_entity_src_syn", "entity_id ncbi_taxonomy_id organism_scientific", [("2", "?", "?")])
    expect(cif, "entity_poly", "entity_id type pdbx_strand_id pdbx_target_identifier", [
        ("1", "polypeptide(L)", "A,B", "?"), ("2", "polyribonucleotide", "C,D", "?"),
    ])
    sequences = {}
    for key, raw, canonical in rows(cif, "entity_poly", "entity_id pdbx_seq_one_letter_code "
                                    "pdbx_seq_one_letter_code_can"):
        sequences[key] = "".join(raw.split())
        if sequences[key] != "".join(canonical.split()):
            raise ValueError("Reassess modified monomers")
    rna, deposited = sequences["2"], sequences["1"]
    if (len(rna) != 8 or hashlib.sha256(rna.encode()).hexdigest() != RNA_SHA256
            or len(deposited) != 349 or deposited != sequence[827:1176] or deposited[104] != "M"
            or any(k.startswith("_struct_ref_seq_dif.") for k in cif)):
        raise ValueError("Recheck the deposited 3Q0N pair")
    refs = rows(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform "
                "pdbx_align_begin pdbx_seq_one_letter_code")
    if sorted((*row[:-1], "".join(row[-1].split())) for row in refs) != [
        ("1", "UNP", "Q14671", "1", "?", "828", deposited),
        ("2", "PDB", "3Q0N", "2", "?", "?", rna),
    ]:
        raise ValueError("Recheck polymer reference fields")
    aligned = [(str(i), "1", "3Q0N", author, "1", "349", "Q14671", "828", "1176", "828", "1176")
               for i, author in enumerate("AB", 1)]
    aligned.extend((str(i), "2", "3Q0N", author, "1", "8", "3Q0N", "1", "8", "1", "8")
                   for i, author in enumerate("CD", 3))
    expect(cif, "struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
           "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
           "pdbx_auth_seq_align_end", aligned)
    return rna, deposited


def crystal(cif: dict, rna: str, deposited: str) -> list[dict]:
    chains = coverage(cif, rna, deposited, LAYOUT, alternate_sites=ALTERNATES)
    expect(cif, "pdbx_struct_assembly", "id method_details", [("1", "PISA"), ("2", "PISA")])
    for chain, last in (("A", 341), ("B", 340), ("C", 8), ("D", 7)):
        if chains[chain]["any_positive_occupancy"] != [[1, last]] or chains[chain]["zero_only"]:
            raise ValueError("Recheck 3Q0N partner coverage")
    return assemblies(cif, chains, LAYOUT)


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    version = release(directory / HEADER, inputs[UNIPROT], HEADER_SHA256, RELEASE_AND_BODY)
    check_article(inputs[ARTICLE])
    check_manuscript(inputs[MANUSCRIPT])
    entry = json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys)
    sequence = reference(entry)
    cif = read_cif(inputs[PDB])
    rna, deposited = polymers(cif, sequence)
    copies = crystal(cif, rna, deposited)
    span = [828, 1176]
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pdb": "3Q0N", "revision": "1.3",
                  "method": "X-RAY DIFFRACTION", "resolution_angstrom": 2.4,
                  "collection_date": "2008-07-05", "space_group": "C 1 2 1",
                  "search_model_pdb": "1M8Y", "search_model_source": "PMC3063405",
                  "related_deposits": DEPOSITS.copy()},
        "observation": "Synthetic erk2 NRE RNA in complex with the Pumilio homology domain of human PUM1",
        "coordinates": "one-based inclusive", "assemblies": copies,
        "rna": {"entity": "2", "label_span": [1, 8], "author_span": [1, 8], "synthetic": True,
                "taxon": None, "transcript": None,
                "sequence_sha256": hashlib.sha256(rna.encode()).hexdigest()},
        "assayed_protein": {
            "entity": "1", "label_span": [1, 349], "reference_span": span, "author_span": [828, 1176],
            "assayed_isoform": None, "matched_residues": len(deposited),
            "segment_sha256": hashlib.sha256(deposited.encode()).hexdigest(),
            "alternate_sites": [{"label_chain": chain, "label_position": pos, "atom": atom,
                                 "occupancies": dict(weights)}
                                for (chain, pos, atom), weights in ALTERNATES.items()],
        },
        "protein_reference": {
            "accession": "UniProtKB:Q14671", "displayed": "Q14671-1", "taxon": "NCBITaxon:9606",
            "release": version, "entry_version": 213, "sequence_version": 3, "length": len(sequence),
            "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            "features": pum1.check_repeats(entry, span),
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
    print(f"Verified one 3Q0N example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
