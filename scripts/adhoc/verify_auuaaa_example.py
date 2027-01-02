"""Check the 8E3I variant as a separate private study, #452, 2027-01-02 UTC.

Read a pinned model, UniProt records, PubMed metadata and Europe PMC JATS.
Print a digest only. Optionally save one assessment without source sequences.
"""

import argparse
import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_aauaaa_example as original
from scripts.adhoc.aauaaa_coverage import VARIANT_DOI, VARIANT_PMID, VARIANT_TITLE, coverage
from scripts.adhoc.partner_crystal import expect
from scripts.adhoc.partner_sources import primary_abstract, release, snapshots
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.screen_partner_candidates import CANDIDATES, screen
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp/partner452"
PDB, ARTICLE, PAPER = original.CONTROL, original.OTHER, "PMC9745836.xml"
HEADERS = original.HEADERS.copy()
DIGESTS = {name: original.DIGESTS[name] for name in (PDB, ARTICLE, *HEADERS)}
DIGESTS[PAPER] = "7e83f053b740925bf07c8b2fb911694f3274e84cddb584d68d18b64294150ebe"
PMCID = "PMC9745836"
# Independent of a file refresh. Review the six cited passages before accepting new text.
PASSAGES_SHA256 = "db791d9df1728f06bdd2434e6aa3d8b4ebdc4cd2a5ab6820838057e35ea54d3b"


def passage(root: ET.Element, path: str, *anchors: str) -> str:
    matches = root.findall(path)
    if len(matches) != 1:
        raise ValueError(f"Recheck unique evidence location {path}")
    text = " ".join("".join(matches[0].itertext()).split())
    if not all(anchor in text for anchor in anchors):
        raise ValueError(f"Recheck evidence in {path}")
    return text


def evidence(inputs: dict) -> str:
    """Return the reported RNA only after checking the study and its specific claims."""
    abstract = primary_abstract(inputs[ARTICLE], VARIANT_PMID, VARIANT_DOI, VARIANT_TITLE)
    ids = ET.fromstring(inputs[ARTICLE]).findall("PubmedArticle/PubmedData/ArticleIdList/ArticleId")
    if ([i.text for i in ids if i.get("IdType") == "pmc"] != [PMCID]
            or "in complex with the AUUAAA PAS" not in abstract):
        raise ValueError("Recheck PubMed binding and article link")
    root = ET.fromstring(inputs[PAPER])
    for kind, identifier in (("pmcid", PMCID), ("pmid", VARIANT_PMID), ("doi", VARIANT_DOI)):
        elements = root.findall(f"front/article-meta/article-id[@pub-id-type='{kind}']")
        if [i.text for i in elements] != [identifier]:
            raise ValueError("Recheck full text identifiers")
    if passage(root, "front/article-meta/title-group/article-title") != VARIANT_TITLE.rstrip("."):
        raise ValueError("Recheck full text title")
    caption = passage(root, "body//fig[@id='RNA079322GUTF1']/caption",
                      "CPSF160–WDR33–CPSF30–AUUAAA", "Isoform 2 studied here lacks residues 191–215")
    methods = passage(root, "body//sec[title='Protein expression and purification']/p[1]",
                      "CPSF30 (isoform 2)", "carboxy-terminal", "His tag")
    template = passage(root, "body//sec[title='Model building and refinement']/p[1]",
                       "PDB 6DNH", "starting model", "AUUAAA")
    results = "body/sec[title='RESULTS']/sec"
    overall = passage(root, results + "[title='Overall structure of human mPSF in complex with AUUAAA']/p[1]",
                      "AUUAAA", "2.53", "Fip1", "not present in the EM density")
    binding = results + "[title='Binding mode of AUUAAA']/p"
    density = passage(root, binding + "[1]", "AUUAAA", "well-defined EM density", "Fig. 2A",
                      "5′ phosphate", "(C7)")
    contacts = passage(root, binding + "[2]", "AUUAAA", "ZF2 of CPSF30", "WDR33", "Fig. 2C")
    # Each passage has normalized whitespace, so the newline separator is unambiguous.
    reviewed = original.digest("\n".join((caption, methods, template, overall, density, contacts)))
    if reviewed != PASSAGES_SHA256:
        raise ValueError(f"Recheck the six primary evidence passages (SHA-256 {reviewed})")
    sequences = re.findall(r"\b[ACGU]{11}\b", overall)
    if len(sequences) != 1:
        raise ValueError("Recheck the RNA reported in Results")
    return sequences[0]


def model(cif: dict, reported: str) -> tuple[dict, dict]:
    history = rows(cif, "pdbx_audit_revision_history",
                   "data_content_type major_revision minor_revision revision_date")
    if [r[1:] for r in history if r[0] == "Structure model"][-1:] != [("1", "1", "2024-06-12")]:
        raise ValueError("Recheck the 8E3I model revision")
    expect(cif, "pdbx_database_related", "db_name db_id content_type",
           [("EMDB", "EMD-27866", "associated EM volume")])
    expect(cif, "em_3d_fitting", "entry_id id", [("8E3I", "1")])
    expect(cif, "em_3d_fitting_list", "3d_fitting_id source_name pdb_entry_id type",
           [("1", "PDB", "6DNH", "experimental model")])
    starts, segments = screen(cif, "8E3I")
    if starts["AUUAAA"] != [2] or starts["AAUAAA"]:
        raise ValueError("Recheck variant and exact AAUAAA exclusion")
    rna, = [p for p in CANDIDATES["8E3I"][1] if p.accession == "8E3I"]
    seq, = [s for k, s in rows(cif, "entity_poly", "entity_id pdbx_seq_one_letter_code") if k == rna.entity]
    if "".join(seq.split()) != reported:
        raise ValueError("The paper and deposited RNA differ")
    expect(cif, "entity", "id type src_method", [
        ("1", "polymer", "man"), ("2", "polymer", "man"), (rna.entity, "polymer", "syn"),
        ("4", "polymer", "man"), ("5", "non-polymer", "syn"),
    ])
    expect(cif, "pdbx_entity_src_syn", "entity_id pdbx_beg_seq_num pdbx_end_seq_num ncbi_taxonomy_id",
           [(rna.entity, str(rna.first), str(rna.last), "9606")])
    span = [rna.first, rna.last]
    return {
        "label_chain": rna.labels, "author_chain": rna.authors, "label_span": span,
        "author_span": [rna.db_first, rna.db_first + rna.last - rna.first],
        "sequence_sha256": original.digest(reported), "synthetic": True, "taxon": None, "transcript": None,
        "deposited_source": {"entity": rna.entity, "label_span": span, "taxon": "NCBITaxon:9606"},
        "motif": "AUUAAA", "motif_span": [2, 7], "bound": True, "exact_aauaaa_match": False,
        "reported_density": {"source": PMCID, "figure": "2A", "ordered": [2, 7], "following_phosphate": 8},
    }, segments


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    for name, pins in HEADERS.items():
        if release(directory / (name + ".headers"), inputs[name], *pins) != original.VERSION:
            raise ValueError("Recheck the UniProtKB release")
    reported = evidence(inputs)
    cif = read_cif(inputs[PDB])
    rna, segments = model(cif, reported)
    polymers = coverage(cif, pdb="8E3I")
    partners = []
    for accession in original.PARTNERS:
        entry = json.loads(inputs[accession + ".json"], object_pairs_hook=unique_keys)
        partner = original.aligned_partner(entry, inputs[original.ISOFORM], accession, segments, pdb="8E3I")
        partner.update(author_chain=polymers[partner["chain"]]["author"],
                       role="complex member" if accession == "Q10570" else "direct recognition",
                       role_source="PMID:" + VARIANT_PMID,
                       assayed_isoform="O95639-2" if accession == "O95639" else None)
        if accession == "O95639":
            partner["isoform_evidence"] = {"source": PMCID, "figure": "1A", "absent_parent_span": [191, 215]}
            partner["reported_c_terminal_tag"] = "His"
        partners.append(partner)
    result = {
        "format_version": 1,
        "example": {
            "study": {"pmid": VARIANT_PMID, "doi": VARIANT_DOI, "pdb": "8E3I", "revision": "1.1",
                      "method": "ELECTRON MICROSCOPY", "resolution_angstrom": 2.53,
                      "emdb": "EMD-27866", "starting_model_pdb": "6DNH", "starting_model_source": PMCID},
            "coordinates": "one-based inclusive label positions", "rna": rna, "partners": partners,
            "assembly": {"id": "1", "polymers": polymers, "zinc_labels": ["E", "F", "G"]},
            "sample_only": {"name": "Fip1", "source": PMCID, "observed_in_density": False},
            "source_sha256": {**DIGESTS, **{k + ".headers": v[0] for k, v in HEADERS.items()}},
        },
    }
    if apply:
        path = directory / "assessment.json"
        check_file(path, optional=True)
        save_once(path, encoded(result))
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--apply", action="store_true", help="save one private assessment")
    args = parser.parse_args(argv)
    payload = encoded(run(DIRECTORY, apply=args.apply))
    print(f"Verified one 8E3I example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
