"""Verify a private AAUAAA observation and its bound motif control, #434, #452 and #453, 2027-01-02 UTC.

Read pinned 6DNH and 8E3I models, UniProtKB records and primary evidence.
Report a receipt only. Save one assessment without sequences on explicit request.
"""

import argparse
import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.aauaaa_coverage import DOI, PMID, TITLE, coverage
from scripts.adhoc.partner_crystal import expect
from scripts.adhoc.partner_sources import primary_abstract, release, snapshots
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.screen_partner_candidates import CANDIDATES, screen
from scripts.adhoc.screen_partner_candidates import DIGESTS as ARCHIVES
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp/partner434"
PDB, CONTROL = "6dnh-v1-2.cif.gz", "8e3i-v1-1.cif.gz"
ASSAY = "PMC5816196.isoform.json"
ARTICLE, RESULTS = "PMID_29208711.xml", "PMC5816196.density.json"
OTHER, ISOFORM = "PMID_36130077.xml", "O95639-2.fasta"
VERSION = "2026_04"
DIGESTS = {
    PDB: ARCHIVES[PDB], CONTROL: ARCHIVES[CONTROL],
    ARTICLE: "d1aab56eb5e79272d555605675e8d498e5a20bb83cfadaf69c10418c374aad58",
    ASSAY: "77b8e3f7c6f098656407d16947735d8a2185a149f4b80f24f69484e624d6dfd9",
    RESULTS: "4ffa044f36f04c033447f7206d72db598c1a6fb238ab107e3ba2272a76986a98",
    OTHER: "1ddc125513169e1dbc816c6e6ef03d279b0db4e5fdb5b83786516de2f054eaaf",
    "Q10570.json": "94a5e2245903812b1bece33b7024ff95e9a0baaa472b7e67b9956bbfb46f3b0c",
    "O95639.json": "252eb8fb5ca6da838e9048f159b1313c4ce1c6d792b0dc9a16c3a8a37546aeb7",
    "Q9C0J8.json": "e561589567f959f274b6e1b12870e489ea24a601f86139f469bf8514e427c836",
    ISOFORM: "e5daebbbc85624b9f782c76745d48e5d11535f81aa17eccecd1f258e164ea145",
}
# Digest of header block, then digest of the exact release line followed by body.
HEADERS = {
    "Q10570.json": ("c9d813211b2f83a0e280ce32fc34081233754ea51bb8686492c842e4500c80dc",
                    "e2d39c82775ae596631ab28f463c65eda0d8d6f3c67a4853ea01a13e4224af84"),
    "O95639.json": ("48151164a05e67b1853cf5dbdc7879806b55eb0ef7d6aa7ff5c28ffc5a581575",
                    "b467f3d9c7579366f6f3f44ed9a947fe95136c1c57faa074c56d7c6cf10a72d9"),
    "Q9C0J8.json": ("c84bd6c4a260a580f49da82f71f50f04e686a49f3921889be840d9b0f67f566e",
                    "1ff6284e6e8f6ec6eb080096f8daf7a77b85f2ae30e7e684bfce7d99f0c8a990"),
    ISOFORM: ("5042336588b89a5c3f28eee29f2858c3a11b34492839440d0ef9dcd5dfab6778",
              "326c6b0149c636448bf71232bfb2f18229f2b47f8bdbab789161fdcc024a53a9"),
}
EXCERPT = "8baf947f68cc6c72eb8c647d0109d26a9e55ed8ee29bb63eb5031e7ff03baa24"
# Separate pins for the full-length protein in Results and the isoform statement in Methods.
CONSTRUCT_EXCERPT = "69067473c01dbeb5e60393351e6b6e0170c689e6987769acb8a7b2c9fb35ed0c"
ISOFORM_EXCERPT = "ba34a9efec684cec04011977bf3de2857700ebe7268245d392b33d65a031a8de"
# Match the aliases used in the paper to reviewed names in the parent entries.
# The versions and lengths refer to the parent, including for O95639.
PARTNERS = {
    "Q10570": ("CPSF1", "Cleavage and polyadenylation specificity factor subunit 1",
               "Cleavage and polyadenylation specificity factor 160 kDa subunit",
               209, 2, 1443, None, "A=1-1443"),
    "Q9C0J8": ("WDR33", "pre-mRNA 3' end processing protein WDR33", "WD repeat-containing protein 33",
               198, 2, 1336, "Q9C0J8-1", "B=1-572"),
    "O95639": ("CPSF4", "Cleavage and polyadenylation specificity factor subunit 4",
               "Cleavage and polyadenylation specificity factor 30 kDa subunit",
               204, 1, 269, "O95639-1", "C=1-269"),
}


def digest(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def assay_evidence(data: bytes) -> dict:
    """Verify both 6DNH passages before associating the paper's isoform with a reference."""
    record = json.loads(data, object_pairs_hook=unique_keys)
    if not isinstance(record, dict):
        raise ValueError("Recheck 6DNH assay source and locations")
    construct = record.pop("results_excerpt", None)
    isoform = record.pop("methods_excerpt", None)
    if record != {
        "pmcid": "PMC5816196", "pmid": PMID, "doi": DOI,
        "representation": "Selected text from the indexed PMC article",
        "results_location": "Results, Structure Determination",
        "methods_location": "Methods, Protein Expression and Purification",
    }:
        raise ValueError("Recheck 6DNH assay source and locations")
    if not isinstance(construct, str) or digest(construct) != CONSTRUCT_EXCERPT:
        raise ValueError("Recheck full-length CPSF30 in 6DNH Results")
    if not isinstance(isoform, str) or digest(isoform) != ISOFORM_EXCERPT:
        raise ValueError("Recheck CPSF30 isoform in 6DNH Methods")
    return {
        "source": record["pmcid"], "file": ASSAY, "results": record["results_location"],
        "methods": record["methods_location"], "absent_parent_span": [191, 215],
    }


def publications(inputs: dict) -> None:
    abstract = primary_abstract(inputs[ARTICLE], PMID, DOI, TITLE)
    ids = ET.fromstring(inputs[ARTICLE]).findall("PubmedArticle/PubmedData/ArticleIdList/ArticleId")
    if ([i.text for i in ids if i.get("IdType") == "pmc"] != ["PMC5816196"]
            or "directly by both CPSF-30 and WDR33" not in abstract
            or "CPSF-160 functions as an essential scaffold" not in abstract or "AAUAAA" not in abstract):
        raise ValueError("Recheck recognition roles and link to the Results")
    record = json.loads(inputs[RESULTS], object_pairs_hook=unique_keys)
    excerpt = record.pop("excerpt")
    if record != {
        "pmcid": "PMC5816196", "pmid": PMID, "doi": DOI,
        "location": "Results, paragraph citing Fig. 4A",
        "representation": "Selected clause from the rendered PMC article",
    } or digest(excerpt) != EXCERPT:
        raise ValueError("Recheck the reported density for the six bases and the following nucleotide")
    title = "Molecular basis for the recognition of the AUUAAA polyadenylation signal by mPSF."
    other = primary_abstract(inputs[OTHER], "36130077", "10.1261/rna.079322.122", title)
    if "in complex with the AUUAAA PAS" not in other:
        raise ValueError("Recheck binding in the counterexample")


def isoform_sequence(entry: dict, fasta: bytes) -> str:
    """Check the actual isoform record against the parent annotation independently."""
    header, *body = fasta.decode("ascii").splitlines()
    sequence = "".join(body)
    if header.split()[0] != ">sp|O95639-2|CPSF4_HUMAN" or len(sequence) != 244:
        raise ValueError("Recheck O95639-2 FASTA identity and length")
    variants = [iso for note in entry["comments"] if note["commentType"] == "ALTERNATIVE PRODUCTS"
                for iso in note["isoforms"] if "O95639-2" in iso["isoformIds"]]
    features = [f for f in entry["features"] if f.get("featureId") == "VSP_008601"]
    if (len(variants) != 1 or variants[0]["isoformSequenceStatus"] != "Described"
            or variants[0]["sequenceIds"] != ["VSP_008601"] or len(features) != 1
            or features[0]["type"] != "Alternative sequence" or features[0].get("alternativeSequence")
            or encoded(features[0]["location"]) != encoded({
                "start": {"modifier": "EXACT", "value": 191}, "end": {"modifier": "EXACT", "value": 215},
            })):
        raise ValueError("Recheck the isoform annotation")
    parent = entry["sequence"]["value"]
    if sequence != parent[:190] + parent[215:]:
        raise ValueError("Recheck alternative sequence against the isoform FASTA")
    return sequence


def aligned_partner(entry: dict, fasta: bytes, accession: str, segments: dict, *, pdb: str) -> dict:
    """Share only the reference comparison. Each reader supplies its own experimental claims."""
    resolution = {"6DNH": "3.40 A", "8E3I": "2.53 A"}[pdb]
    gene, name, alias, version, sv, length, displayed, xref = PARTNERS[accession]
    # screen() checks these same polymer, chain and interval rows in the archive.
    polymer, = [p for p in CANDIDATES[pdb][1] if p.accession == accession]
    chain, first, width = polymer.labels, polymer.first, polymer.last - polymer.first + 1
    iso = "O95639-2" if accession == "O95639" else None
    if (polymer.db_first != 1 or polymer.isoform != (iso or "?")
            or not xref.startswith(polymer.authors + "=")):
        raise ValueError(f"Recheck {pdb} reference alignment")
    description = entry["proteinDescription"]
    if (entry["uniProtkbId"] != gene + "_HUMAN"
            or [g["geneName"]["value"] for g in entry["genes"]] != [gene]
            or description["recommendedName"]["fullName"]["value"] != name
            or alias not in [a["fullName"]["value"] for a in description["alternativeNames"]]):
        raise ValueError("Recheck the protein identity for the published recognition role")
    audit, seq = entry["entryAudit"], entry["sequence"]
    parent = seq["value"]
    ids = [iso["isoformIds"] for note in entry["comments"] if note["commentType"] == "ALTERNATIVE PRODUCTS"
           for iso in note["isoforms"] if iso["isoformSequenceStatus"] == "Displayed"]
    if (entry["primaryAccession"] != accession or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 9606 or ids != ([[displayed]] if displayed else [])
            or encoded([audit["entryVersion"], audit["sequenceVersion"], seq["length"], len(parent)])
            != encoded([version, sv, length, length])):
        raise ValueError("Recheck reviewed UniProtKB parent, versions and length")
    links = [x for x in entry["uniProtKBCrossReferences"] if (x["database"], x["id"]) == ("PDB", pdb)]
    if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != [
        ("Chains", xref), ("Method", "EM"), ("Resolution", resolution)
    ]:
        raise ValueError(f"Recheck the parent entry's {pdb} cross-reference")
    reference = isoform_sequence(entry, fasta) if iso else parent
    segment = segments[(accession, iso or "?", 1, width)]
    if segment != reference[:width] or len(segment) != width:
        raise ValueError(f"Recheck {pdb} chain {chain} against its selected reference")
    return {
        "chain": chain, "gene": gene,
        "protein_reference": {
            "accession": "UniProtKB:" + accession, "taxon": "NCBITaxon:9606", "release": VERSION,
            "entry_version": version, "sequence_version": sv, "displayed": displayed,
            "length": length, "sequence_sha256": digest(parent), "pdb_cross_reference": xref,
        },
        "alignment": {
            "reference_isoform": iso, "reference_span": [1, width], "label_span": [first, first + width - 1],
            "reference_length": len(reference), "reference_sha256": digest(reference),
            "segment_sha256": digest(segment), "matched_residues": width,
            "expression_tag": [1, first - 1] if first > 1 else None,
            "isoform_source": ISOFORM if iso else None,
        },
    }


def polymers(cif: dict, control: dict) -> tuple[dict, dict]:
    for model, revision in ((cif, ("1", "2", "2024-03-13")), (control, ("1", "1", "2024-06-12"))):
        history = rows(model, "pdbx_audit_revision_history",
                       "data_content_type major_revision minor_revision revision_date")
        if [r[1:] for r in history if r[0] == "Structure model"][-1:] != [revision]:
            raise ValueError("Recheck the deposited model revision")
    starts, segments = screen(cif, "6DNH")
    other, _ = screen(control, "8E3I")
    if starts["AAUAAA"] != [8] or other["AUUAAA"] != [2] or other["AAUAAA"]:
        raise ValueError("Recheck the exact motif and bound variant")
    polymer, = [p for p in CANDIDATES["6DNH"][1] if p.accession == "6DNH"]
    label_span = [polymer.first, polymer.last]
    author_span = [polymer.db_first, polymer.db_first + polymer.last - polymer.first]
    expect(cif, "entity", "id type src_method", [
        ("1", "polymer", "man"), ("2", "polymer", "man"), ("3", "polymer", "man"),
        (polymer.entity, "polymer", "syn"), ("5", "non-polymer", "syn"),
    ])
    expect(cif, "pdbx_entity_src_syn", "entity_id pdbx_beg_seq_num pdbx_end_seq_num ncbi_taxonomy_id",
           [(polymer.entity, str(polymer.first), str(polymer.last), "10633")])
    rna, = [seq for entity, seq in rows(cif, "entity_poly", "entity_id pdbx_seq_one_letter_code")
            if entity == polymer.entity]
    return {"label_chain": polymer.labels, "author_chain": polymer.authors, "label_span": label_span,
            "sequence_sha256": digest("".join(rna.split())), "transcript": None,
            "synthetic": True, "taxon": None, "author_span": author_span,
            "deposited_source": {"entity": polymer.entity, "label_span": label_span,
                                 "taxon": "NCBITaxon:10633"},
            "motif": "AAUAAA", "motif_span": [8, 13], "exact_match": True,
            "reported_density": {"source": "PMC5816196", "figure": "4A", "ordered": [8, 13],
                                 "weak": [14, 14]}}, segments


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = snapshots(directory, DIGESTS)
    for name, pins in HEADERS.items():
        if release(directory / (name + ".headers"), inputs[name], *pins) != VERSION:
            raise ValueError("Recheck the UniProtKB release")
    publications(inputs)
    assay = assay_evidence(inputs[ASSAY])
    cif = read_cif(inputs[PDB])
    rna, segments = polymers(cif, read_cif(inputs[CONTROL]))
    partners = []
    for accession in PARTNERS:
        entry = json.loads(inputs[accession + ".json"], object_pairs_hook=unique_keys)
        partner = aligned_partner(entry, inputs[ISOFORM], accession, segments, pdb="6DNH")
        partner.update(role="scaffold" if accession == "Q10570" else "direct recognition",
                       role_source="PMID:29208711", assayed_isoform=None)
        if accession == "O95639":
            # aligned_partner already compared the 244-residue FASTA, VSP_008601 and chain C.
            partner.update(assayed_isoform="O95639-2", isoform_evidence=assay)
        partners.append(partner)
    chains = coverage(cif)
    result = {
        "format_version": 3,
        "example": {
            "study": {"pmid": PMID, "doi": DOI, "pdb": "6DNH", "revision": "1.2",
                      "method": "ELECTRON MICROSCOPY", "resolution_angstrom": 3.4},
            "coordinates": "one-based inclusive label positions", "rna": rna, "partners": partners,
            "assembly": {"id": "1", "polymers": chains, "zinc_labels": ["E", "F", "G"]},
            "source_sha256": {**DIGESTS, **{k + ".headers": v[0] for k, v in HEADERS.items()}},
        },
        "control": {"pdb": "8E3I", "revision": "1.1", "pmid": "36130077", "bound": True,
                    "motif": "AUUAAA", "motif_span": [2, 7], "exact_aauaaa_match": False},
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
    print(f"Verified one 6DNH example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
