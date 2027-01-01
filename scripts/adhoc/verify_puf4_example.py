"""Verify one yeast Puf4 observation for #377, 2027-01-01 UTC.

Read pinned private article, manuscript, archive and reference files. Return
the deposited match alongside the paper's distinct claims, and optionally
save one private observation. No inference of the complete assayed sequences.
"""

import argparse
import hashlib
import json
import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.partner_crystal import Layout, assemblies, coverage, expect
from scripts.adhoc.partner_sources import primary_abstract, pumilio_features, release, snapshots
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp/partner377"
UNIPROT, HEADER = "P25339.json", "P25339.json.headers"
HEADER_SHA256 = "b84620e79589acab8ffef45824e48ac7fb383d8e0a823f64f4c9641660d74f1a"
RELEASE_AND_BODY = "e84081ce45ab14e7e461f243d816c4af0d5a00fbe680a8829ec5bc9962fe22f7"
PDB, ARTICLE, MANUSCRIPT = "3bx2-v1-2.cif.gz", "PMID_18327269.xml", "PMC2802072.html"
DIGESTS = {
    UNIPROT: "be5c6726f7ef102c6b140137293b51878ededf6dd6a6e508830480adb34f8ae2",
    PDB: "d7900ba3bf5d6dbd0d0d0a9923297ef6ed9868fe08dd3dafd01f8c73945e855b",
    ARTICLE: "b25ed7fba0c6ed7187ecb04c216186908227ea91f02b5a7b9a07967fa0318195",
    MANUSCRIPT: "6bac54a8ad14ea13627dddde8380c2c127b9cbbcbb0525af28724c634cb0cdb8",
}
RNA_SHA256 = "479f7d2348550b9b7879a8c2291f6969fb4daf5b2b42f3c19db60ff171969c3b"
PMID, DOI = "18327269", "10.1038/nsmb.1390"
TITLE = ("Basis of altered RNA-binding specificity by PUF proteins revealed by "
         "crystal structures of yeast Puf4p.")
DEPOSITS = ["3BWT", "3BX2", "3BX3"]
LAYOUT = Layout(
    "AB", "CD", "CD", "AB", protein_offset=553,
    nonpolymers={"3": ("SO4", tuple("EFGHKLMN")), "4": ("NA", tuple("IJ")), "5": ("HOH", tuple("OPQR"))},
    extras=("E,F,G,H,O,Q", "I,J,K,L,M,N,P,R"), assembly_details="author_and_software_defined_assembly",
)
FEATURES = (
    ("Domain", "PUM-HD", 539, 888, (("ECO:0000255", "PROSITE-ProRule", "PRU00318"),)),
    ("Repeat", "Pumilio 1", 563, 598, ()),
    ("Repeat", "Pumilio 2", 599, 634, ()),
    ("Repeat", "Pumilio 3", 635, 671, ()),
    ("Repeat", "Pumilio 4", 672, 707, ()),
    ("Repeat", "Pumilio 5", 708, 743, ()),
    ("Repeat", "Pumilio 6", 744, 783, ()),
    ("Repeat", "Pumilio 7", 784, 821, ()),
    ("Repeat", "Pumilio 8", 823, 861, ()),
)
# Hash the reviewed, whitespace-normalized paragraphs including inline markup's text.
# Recognition sequence, construct, RNA, structure determination and deposition assignments.
PARAGRAPHS = {
    "P9": "8ed44e64b82731f4b955506641f6419798be6b33543aa6823cd8da1db0db66d5",
    "P25": "a84bdb40f4cdf2f8b591e2de8a6e98e463cad9452e68b410babf9dd9f1945ce7",
    "P27": "0b8df13b2a2c77e935027244bf4a7d8adacfeda9b1014a6c1b10fc7864aeb9c3",
    "P28": "5ca66387aa4221be10b5cdc3199e407b2349158d6b8bff0d88f2a1c4d4af535e",
    "P31": "7fd1f45f0f0bca363e59e42a535af4dfc18631338d187d7a76a754a243bf62d5",
}


def check_repeats(entry: dict, span: list[int]) -> list[dict]:
    if span != [554, 888] or any(type(x) is not int for x in span):
        raise ValueError("Reassess the Puf4 reference span")
    return pumilio_features(entry, span, 888, FEATURES)


def check_article(data: bytes) -> None:
    abstract = primary_abstract(data, PMID, DOI, TITLE)
    root = ET.fromstring(data)
    pmc = root.findall("./PubmedArticle/PubmedData/ArticleIdList/ArticleId[@IdType='pmc']")
    banks = root.findall("./PubmedArticle/MedlineCitation/Article/DataBankList/DataBank[DataBankName='PDB']")
    if (not all(word in abstract for word in ("yeast Puf4p", "crystal structures", "9-nucleotide"))
            or [x.text for x in pmc] != ["PMC2802072"] or len(banks) != 1
            or [x.text for x in banks[0].findall("AccessionNumberList/AccessionNumber")] != DEPOSITS):
        raise ValueError("Recheck the article, manuscript and sibling deposits")


class Manuscript(HTMLParser):
    """Read selected PMC paragraphs with inline text in document order."""

    def __init__(self):
        super().__init__()
        self.metadata = {}
        self.paragraphs = {}
        self.current = None
        self.inline: list[str] = []

    def handle_starttag(self, tag, attrs):
        if self.current:
            # HTMLParser does not imply an end tag for a paragraph before a
            # block element. Admit only the inline vocabulary in this snapshot.
            if tag not in {"em", "a", "sup", "strong"} or (tag == "a" and tag in self.inline):
                raise ValueError("Ambiguous manuscript paragraph")
            self.inline.append(tag)
            return
        if tag not in {"p", "meta"}:
            return
        # HTML keeps the first duplicate attribute, while dict would keep the last.
        names = [name for name, _ in attrs]
        if tag == "p" and names.count("id") > 1:
            raise ValueError("Ambiguous manuscript paragraph")
        if tag == "meta" and (names.count("name") > 1 or names.count("content") > 1):
            raise ValueError("Ambiguous manuscript metadata")
        fields = dict(attrs)
        if tag == "meta":
            self.metadata.setdefault(fields.get("name"), []).append(fields.get("content"))
        if tag == "p" and fields.get("id") in PARAGRAPHS:
            key = fields["id"]
            if key in self.paragraphs:
                raise ValueError("Ambiguous manuscript paragraph")
            self.current = key
            self.paragraphs[key] = []

    def handle_startendtag(self, tag, attrs):
        # In HTML a slash does not close a non-void inline element.
        if self.current:
            raise ValueError("Ambiguous manuscript paragraph")
        super().handle_startendtag(tag, attrs)

    def handle_data(self, data):
        if self.current:
            self.paragraphs[self.current].append(data)

    def handle_endtag(self, tag):
        if not self.current:
            return
        if tag == "p" and not self.inline:
            self.current = None
        elif not self.inline or self.inline.pop() != tag:
            raise ValueError("Ambiguous manuscript paragraph")


def check_manuscript(data: bytes, rna: str) -> None:
    article = Manuscript()
    article.feed(data.decode("utf-8"))
    article.close()
    expected = {"title": TITLE.rstrip("."), "doi": DOI, "pmid": PMID,
                "abstract_html_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/"}
    if any(article.metadata.get(f"citation_{k}") != [v] for k, v in expected.items()):
        raise ValueError("Recheck manuscript identity")
    paragraphs = {key: " ".join("".join(text).split()) for key, text in article.paragraphs.items()}
    if article.current or f"HO endonuclease mRNA, {rna} (" not in paragraphs.get("P9", ""):
        raise ValueError("Recheck the recognition sequence in the paper")
    for key, digest in PARAGRAPHS.items():
        if hashlib.sha256(paragraphs.get(key, "").encode()).hexdigest() != digest:
            raise ValueError(f"Recheck reviewed manuscript paragraph {key}")


def reference(entry: dict) -> str:
    audit, sequence = entry["entryAudit"], entry["sequence"]
    if (entry["primaryAccession"] != "P25339" or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 559292 or entry["genes"][0]["geneName"]["value"] != "PUF4"
            or entry["organism"]["scientificName"] != "Saccharomyces cerevisiae (strain ATCC 204508 / S288c)"
            or (audit["entryVersion"], audit["sequenceVersion"]) != (207, 2)
            or len(sequence["value"]) != 888 or sequence["length"] != 888
            or any(c["commentType"] == "ALTERNATIVE PRODUCTS" for c in entry["comments"])):
        raise ValueError("Recheck the yeast Puf4 reference")
    links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", "3BX2")]
    expected = [("Chains", "A/B=554-888"), ("Method", "X-ray"), ("Resolution", "2.84 A")]
    if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != expected:
        raise ValueError("Recheck the UniProtKB structure link")
    citations = [item["citation"] for item in entry["references"]]
    if (not citations or any(c.get("title", "").casefold().rstrip(".") == TITLE.casefold().rstrip(".")
                             for c in citations)
            or any((r["database"], r["id"].lower()) in (("PubMed", PMID), ("DOI", DOI))
                   for c in citations for r in c.get("citationCrossReferences", []))):
        raise ValueError("Reassess the primary study's absence from UniProtKB citations")
    conflicts = [f for f in entry["features"] if f["type"] == "Sequence conflict"]
    exact = {"value": 595, "modifier": "EXACT"}
    if sequence["value"][594] != "A" or conflicts != [{
        "type": "Sequence conflict", "location": {"start": exact, "end": exact},
        "description": "in Ref. 1 and 2", "evidences": [{"evidenceCode": "ECO:0000305"}],
        "alternativeSequence": {"originalSequence": "A", "alternativeSequences": ["R"]},
    }]:
        raise ValueError("Recheck the P25339 sequence conflict")
    return sequence["value"]


def polymers(cif: dict, sequence: str) -> tuple[str, str]:
    """Verify this data collection and the complete deposited polymers."""
    fields = {
        "_entry.id": "3BX2", "_exptl.method": "X-RAY DIFFRACTION",
        "_diffrn_detector.pdbx_collection_date": "2007-07-10",
        "_symmetry.space_group_name_H-M": "P 21 21 21",
        "_refine.ls_d_res_high": "2.84", "_reflns.number_obs": "32060",
        "_refine.ls_number_reflns_obs": "32060",
        "_refine.pdbx_starting_model": "?",
        "_refine.pdbx_method_to_determine_struct": "MOLECULAR REPLACEMENT",
    }
    history = rows(cif, "pdbx_audit_revision_history",
                   "data_content_type major_revision minor_revision revision_date")
    models = [(int(a), int(b), date) for kind, a, b, date in history if kind == "Structure model"]
    if (not models or max(models) != (1, 2, "2024-02-21")
            or any(cif.get(key) != [value] for key, value in fields.items())):
        raise ValueError("Reassess 3BX2 revision 1.2 and its diffraction data")
    expect(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
           [("primary", PMID, DOI, TITLE.rstrip("."))])
    expect(cif, "entity", "id type src_method", [
        ("1", "polymer", "syn"), ("2", "polymer", "man"), ("3", "non-polymer", "syn"),
        ("4", "non-polymer", "syn"), ("5", "water", "nat"),
    ])
    expect(cif, "entity_src_gen", "entity_id pdbx_gene_src_gene pdbx_gene_src_ncbi_taxonomy_id "
           "pdbx_gene_src_scientific_name gene_src_strain pdbx_host_org_ncbi_taxonomy_id "
           "pdbx_host_org_scientific_name pdbx_host_org_strain",
           [("2", "PUF4", "4932", "Saccharomyces cerevisiae", "?", "562", "Escherichia coli", "?")])
    if any(k.startswith("_pdbx_entity_src_syn.") for k in cif):
        raise ValueError("Reassess the synthetic RNA source")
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
    if (len(rna) != 9 or hashlib.sha256(rna.encode()).hexdigest() != RNA_SHA256
            or len(deposited) != 335 or deposited != sequence[553:888]
            or any(k.startswith("_struct_ref_seq_dif.") for k in cif)):
        raise ValueError("Recheck the deposited 3BX2 pair")
    refs = rows(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform "
                "pdbx_align_begin pdbx_seq_one_letter_code")
    if sorted((*row[:-1], "".join(row[-1].split())) for row in refs) != [
        ("1", "UNP", "P25339", "2", "?", "554", deposited),
        ("2", "PDB", "3BX2", "1", "?", "?", "?"),
    ]:
        raise ValueError("Recheck polymer reference fields")
    aligned = [(str(i), "1", "3BX2", author, "1", "335", "P25339", "554", "888", "554", "888")
               for i, author in enumerate("AB", 1)]
    aligned.extend((str(i), "2", "3BX2", author, "1", "9", "3BX2", "1", "9", "1", "9")
                   for i, author in enumerate("CD", 3))
    expect(cif, "struct_ref_seq", "align_id ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg "
           "seq_align_end pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg "
           "pdbx_auth_seq_align_end", aligned)
    return rna, deposited


def crystal(cif: dict, rna: str, deposited: str) -> list[dict]:
    chains = coverage(cif, rna, deposited, LAYOUT, atom_table_absent=True)
    expect(cif, "pdbx_struct_assembly", "id method_details", [("1", "PISA"), ("2", "PISA")])
    for chain, first, last in (("A", 1, 9), ("B", 1, 9), ("C", 7, 334), ("D", 9, 331)):
        if chains[chain]["any_positive_occupancy"] != [[first, last]]:
            raise ValueError("Recheck 3BX2 partner coverage")
    return assemblies(cif, chains, LAYOUT)


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    version = release(directory / HEADER, inputs[UNIPROT], HEADER_SHA256, RELEASE_AND_BODY)
    check_article(inputs[ARTICLE])
    entry = json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys)
    sequence = reference(entry)
    cif = read_cif(inputs[PDB])
    rna, deposited = polymers(cif, sequence)
    check_manuscript(inputs[MANUSCRIPT], rna)
    copies = crystal(cif, rna, deposited)
    span = [554, 888]
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pdb": "3BX2", "revision": "1.2",
                  "method": "X-RAY DIFFRACTION", "resolution_angstrom": 2.84,
                  "collection_date": "2007-07-10", "space_group": "P 21 21 21",
                  "search_model_pdb": "3BWT", "search_model_source": "PMC2802072",
                  "upstream_search_model_pdb": "1M8Z", "related_deposits": DEPOSITS.copy(),
                  "atom_exception_table_present": False},
        "observation": "Synthetic RNA bearing the HO recognition sequence in complex with yeast Puf4",
        "coordinates": "one-based inclusive", "assemblies": copies,
        "rna": {"entity": "1", "label_span": [1, 9], "author_span": [1, 9], "synthetic": True,
                "taxon": None, "transcript": None, "reported_disordered_5prime_bases_outside_deposit": 2,
                "sequence_sha256": hashlib.sha256(rna.encode()).hexdigest()},
        "assayed_protein": {
            "entity": "2", "label_span": [1, 335], "reference_span": span, "author_span": [554, 888],
            "source_taxon": "NCBITaxon:4932", "source_strain": None, "expression_host": "NCBITaxon:562",
            "reported_construct_span": [536, 888], "reported_extra_n_terminal_residues": 4,
            "reported_model_author_spans": {"A": [560, 887], "B": [562, 885]},
            "archive_model_author_spans": {"A": [560, 887], "B": [562, 884]},
            "assayed_isoform": None, "matched_residues": len(deposited),
            "segment_sha256": hashlib.sha256(deposited.encode()).hexdigest(),
        },
        "protein_reference": {
            "accession": "UniProtKB:P25339", "displayed": None, "taxon": "NCBITaxon:559292",
            "release": version, "entry_version": 207, "sequence_version": 2, "length": len(sequence),
            "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            "primary_study_listed": False, "features": check_repeats(entry, span),
            "sequence_conflict": {"position": 595, "reference": "A", "alternative": "R",
                                  "evidenceCode": "ECO:0000305", "deposit_matches_reference": True},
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
    print(f"Verified one 3BX2 example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
